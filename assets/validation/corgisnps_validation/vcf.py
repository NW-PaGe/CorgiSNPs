"""Single-sample VCF/gVCF parsing: per-site read evidence and callability masks.

Supported inputs
----------------
* GATK HaplotypeCaller gVCFs (MycoSNP <sample>.g.vcf.gz): variant records with <NON_REF>,
  reference blocks (INFO END=, FORMAT MIN_DP), FORMAT GT:AD:DP:GQ:PL:SB, INFO RAW_MQandDP/RAW_MQ.
* freebayes VCFs (e.g. CorgiSNPs per-sample VCFs): FORMAT GT:DP:AD:RO:QR:AO:QA:GL(:VAF),
  INFO MQM/MQMR, SRF/SRR/SAF/SAR, RPP, EPP.
Other callers work as long as they use the standard GT/AD/DP/GQ fields.

For each target position the record(s) covering it are found (a record covers POS..END for
reference blocks, POS..POS+len(REF)-1 otherwise). The record starting at the position is the
primary evidence; records that only span it (deletions, MNPs/complex alleles, blocks) are
reported as overlapping records.
"""

import bisect
import fnmatch
import math
import os
import re
from collections import OrderedDict, defaultdict
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .common import LOG, open_text

NON_REF_ALLELES = {"<NON_REF>", "<*>"}
END_RE = re.compile(r"(?:^|;)END=(\d+)")

# Columns produced by evidence_columns(); prefixed per pipeline by the caller.
EVIDENCE_FIELDS = [
    "status",          # record | no_record | no_vcf | wrong_reference | unreadable
    "record_type",     # variant | reference_block | spanning
    "record",          # CHROM:POS REF>ALT[,ALT] (END=...)
    "filter",
    "qual",
    "gt",
    "called_base",     # base this record implies at the target position (N = uncalled, het:X/Y)
    "depth",
    "min_depth",       # reference blocks
    "allele_depths",   # base=reads,...
    "reads_mycosnp_base",
    "reads_corgisnps_base",
    "allele_fraction_called",
    "gq",
    "likelihoods",     # PL or GL
    "mapping_quality",
    "strand_counts",
    "other",           # caller-specific annotations (rank sums, RPP/EPP, VAF, ...)
    "overlapping",     # other records covering the position
    "assessment",
]


# ---------------------------------------------------------------------------
# File handling
# ---------------------------------------------------------------------------

def read_vcf_header(path: str) -> Tuple[List[str], Set[str]]:
    """(sample names, contig names declared in ##contig lines)."""
    contigs = set()  # type: Set[str]
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##contig=<"):
                match = re.search(r"ID=([^,>]+)", line)
                if match:
                    contigs.add(match.group(1))
            elif line.startswith("#CHROM"):
                return [s.strip() for s in line.rstrip("\r\n").split("\t")[9:]], contigs
            elif not line.startswith("#"):
                break
    raise ValueError("no #CHROM header line")


def vcf_stem(path: str) -> str:
    name = os.path.basename(path)
    for suffix in (".g.vcf.gz", ".gvcf.gz", ".vcf.gz", ".g.vcf", ".gvcf", ".vcf", ".bcf"):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def find_files(roots: Sequence[str], patterns: Sequence[str]) -> List[str]:
    """Files under each root (recursively) whose name matches any pattern; a root may be a file."""
    found = []  # type: List[str]
    for root in roots:
        if os.path.isfile(root):
            found.append(root)
            continue
        if not os.path.isdir(root):
            LOG.warning("Not found: %s", root)
            continue
        for directory, _, names in os.walk(root):
            for name in sorted(names):
                if any(fnmatch.fnmatch(name, p) for p in patterns):
                    found.append(os.path.join(directory, name))
    return sorted(set(found))


class SampleVcf(object):
    def __init__(self, path: str):
        self.path = path
        self.stem = vcf_stem(path)
        self.error = None  # type: Optional[str]
        try:
            self.samples, self.contigs = read_vcf_header(path)
        except (OSError, ValueError, EOFError) as error:
            self.samples, self.contigs = [], set()
            self.error = str(error)

    def column_for(self, names: Iterable[str]) -> int:
        """Index (0-based, among sample columns) of the sample to read: an exact name match,
        else the only sample in the file."""
        for name in names:
            if name in self.samples:
                return self.samples.index(name)
        if len(self.samples) == 1:
            return 0
        raise ValueError("{} has {} samples and none named {}".format(
            self.path, len(self.samples), " or ".join(names)))


class VcfIndex(object):
    """Maps sample names to single-sample VCFs, by #CHROM sample name or by file name."""

    def __init__(self, paths: Iterable[str], label: str, linker=None):
        self.label = label
        self.files = [SampleVcf(p) for p in paths]
        self.by_name = defaultdict(list)  # type: Dict[str, List[SampleVcf]]
        self.by_base = defaultdict(list)  # type: Dict[str, List[SampleVcf]]
        for vcf in self.files:
            if vcf.error:
                LOG.warning("%s %s is unreadable (%s); ignored", label, vcf.path, vcf.error)
                continue
            names = set(vcf.samples) | {vcf.stem}
            for name in names:
                self.by_name[name].append(vcf)
            if linker is not None:
                bases = {b for b in (linker.link(n) for n in names) if b is not None}
                for base in bases:
                    self.by_base[base].append(vcf)
        LOG.info("%s: %d file(s) indexed", label, sum(1 for f in self.files if not f.error))

    def find(self, names: Sequence[str], base: Optional[str] = None,
             contigs: Optional[Set[str]] = None) -> Tuple[Optional[SampleVcf], str]:
        """Best VCF for a sample: exact name (header or file stem), then file names starting with
        the name, then the linked base sample if unambiguous. Returns (vcf, note).

        With `contigs` (the comparison's reference contigs), files on that reference are preferred:
        a sample may have VCFs on several references (e.g. a clade-specific one and one called
        against the FKS1/AMR reference). Files without ##contig lines are used if nothing matches."""
        fallback = None  # first candidates found, used when none is on the reference
        for hits, label in self._candidates(names, base):
            if not contigs:
                return self._pick(hits, label)
            fallback = fallback or (hits, label)
            for subset in ([h for h in hits if h.contigs & contigs], [h for h in hits if not h.contigs]):
                if subset:
                    return self._pick(subset, label)
        return self._pick(*fallback) if fallback else (None, "")

    def _candidates(self, names: Sequence[str], base: Optional[str]):
        for name in names:
            if self.by_name.get(name):
                yield self.by_name[name], name
        for name in names:
            hits = [f for f in self.files if not f.error and
                    any(f.stem.startswith(name + s) for s in ("-", "_", "."))]
            if hits:
                yield hits, name
        if base is not None and self.by_base.get(base):
            yield self.by_base[base], base

    def _pick(self, hits: List[SampleVcf], name: str) -> Tuple[Optional[SampleVcf], str]:
        unique = sorted({h.path: h for h in hits}.values(), key=lambda h: h.path)
        if len(unique) > 1:
            note = "{} {} files match {}: {}; using the first".format(
                len(unique), self.label, name, ", ".join(h.path for h in unique))
            LOG.warning(note)
            return unique[0], note
        return unique[0], ""


# ---------------------------------------------------------------------------
# Record parsing
# ---------------------------------------------------------------------------

def _info_dict(info: str) -> Dict[str, str]:
    out = {}
    if info in ("", "."):
        return out
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        elif item:
            out[item] = ""
    return out


def _num(value: Optional[str]) -> Optional[float]:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _fmt_num(value: Optional[float], digits: int = 1) -> str:
    if value is None or math.isnan(value):
        return ""
    if float(value).is_integer():
        return str(int(value))
    return "{:.{}f}".format(value, digits)


class Record(object):
    __slots__ = ("chrom", "pos", "end", "ref", "alts", "qual", "filter", "info", "fmt", "sample")

    def __init__(self, fields: List[str], end: int, sample_col: int):
        self.chrom = fields[0]
        self.pos = int(fields[1])
        self.end = end
        self.ref = fields[3].upper()
        self.alts = [a.upper() if not a.startswith("<") else a for a in fields[4].split(",")] \
            if fields[4] not in ("", ".") else []
        self.qual = fields[5]
        self.filter = fields[6]
        self.info = _info_dict(fields[7])
        keys = fields[8].split(":") if len(fields) > 8 else []
        values = fields[9 + sample_col].split(":") if len(fields) > 9 + sample_col else []
        self.fmt = OrderedDict(zip(keys, values))

    @property
    def is_block(self) -> bool:
        real_alts = [a for a in self.alts if a not in NON_REF_ALLELES]
        return "END" in self.info and not real_alts

    @property
    def alleles(self) -> List[str]:
        return [self.ref] + self.alts

    def describe(self) -> str:
        alts = ",".join(self.alts) if self.alts else "."
        text = "{}:{} {}>{}".format(self.chrom, self.pos, self.ref, alts)
        if "END" in self.info:
            text += " END={}".format(self.info["END"])
        return text

    def gt_indexes(self) -> List[Optional[int]]:
        gt = self.fmt.get("GT", "")
        if not gt:
            return []
        out = []  # type: List[Optional[int]]
        for part in re.split(r"[/|]", gt):
            out.append(int(part) if part.isdigit() else None)
        return out

    def base_at(self, allele_index: int, target: int, ref_base: str) -> Optional[str]:
        """Base of allele `allele_index` at `target`; `ref_base` is the reference base there.

        Returns a base, '-' (deleted by this allele), '*' (deleted upstream), '<NON_REF>', or None
        when it cannot be determined (e.g. the inside of a complex allele of different length)."""
        alleles = self.alleles
        if allele_index >= len(alleles):
            return None
        allele = alleles[allele_index]
        offset = target - self.pos
        if allele in NON_REF_ALLELES:
            return "<NON_REF>"
        if allele == "*":
            return "*"
        if allele.startswith("<"):
            return None
        if allele_index == 0:
            # Reference blocks carry only their first base, so use the reference sequence.
            return ref_base if self.is_block or offset >= len(self.ref) else self.ref[offset]
        if len(allele) == len(self.ref):  # SNP / MNP / same-length complex
            return allele[offset]
        if offset == 0:
            return allele[0]  # anchor base of an indel
        if len(allele) < len(self.ref) and offset >= len(allele):
            return "-"
        return None

    def allele_counts(self) -> Optional[List[Optional[int]]]:
        """Reads per allele (REF first) from AD, or freebayes RO/AO."""
        ad = self.fmt.get("AD")
        if ad and ad != ".":
            counts = [int(x) if x.isdigit() else None for x in ad.split(",")]
            if len(counts) == len(self.alleles):
                return counts
        ro, ao = self.fmt.get("RO"), self.fmt.get("AO")
        if ro is not None and ao is not None:
            counts = [int(ro) if ro.isdigit() else None]
            counts += [int(x) if x.isdigit() else None for x in ao.split(",")]
            if len(counts) == len(self.alleles):
                return counts
        return None

    def depth(self) -> Optional[float]:
        return _num(self.fmt.get("DP")) if self.fmt.get("DP") not in (None, ".") else _num(self.info.get("DP"))

    def mapping_quality(self, called_alt: bool) -> str:
        if "RAW_MQandDP" in self.info:  # GATK 4.1+: sum of squared MQ, depth
            parts = self.info["RAW_MQandDP"].split(",")
            total, dp = _num(parts[0]), _num(parts[1]) if len(parts) > 1 else None
            if total is not None and dp:
                return "RMS {} ({} reads)".format(_fmt_num(math.sqrt(total / dp)), _fmt_num(dp))
        if "RAW_MQ" in self.info:
            total, dp = _num(self.info["RAW_MQ"]), self.depth()
            if total is not None and dp:
                return "RMS {}".format(_fmt_num(math.sqrt(total / dp)))
        if "MQ" in self.info:
            return "MQ {}".format(self.info["MQ"])
        if "MQM" in self.info or "MQMR" in self.info:
            alt, ref = self.info.get("MQM"), self.info.get("MQMR")
            return "alt {} / ref {}".format(_fmt_num(_num(alt)) or "NA", _fmt_num(_num(ref)) or "NA")
        return ""

    def strand_counts(self) -> str:
        sb = self.fmt.get("SB")
        if sb and sb != ".":
            parts = sb.split(",")
            if len(parts) == 4:
                return "ref {}+/{}- alt {}+/{}-".format(*parts)
        keys = ("SRF", "SRR", "SAF", "SAR")
        if all(k in self.info for k in keys):
            return "ref {}+/{}- alt {}+/{}-".format(*(self.info[k] for k in keys))
        return ""

    def other(self) -> str:
        keys = ("BaseQRankSum", "MQRankSum", "ReadPosRankSum", "RPP", "EPP", "SAP", "ODDS", "TYPE")
        items = ["{}={}".format(k, self.info[k]) for k in keys if k in self.info]
        for k in ("VAF", "PS", "PGT"):
            if self.fmt.get(k) not in (None, "", "."):
                items.append("{}={}".format(k, self.fmt[k]))
        return ";".join(items)


# ---------------------------------------------------------------------------
# Lookup
# ---------------------------------------------------------------------------

def collect_records(vcf: SampleVcf, sample_names: Sequence[str],
                    targets: Dict[str, List[int]]) -> Dict[Tuple[str, int], List[Record]]:
    """Stream `vcf` once and return {(chrom, pos): [records covering pos]} for the targets."""
    col = vcf.column_for(sample_names)
    sorted_targets = {c: sorted(set(p)) for c, p in targets.items()}
    found = defaultdict(list)  # type: Dict[Tuple[str, int], List[Record]]
    with open_text(vcf.path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            tab1 = line.find("\t")
            chrom = line[:tab1]
            positions = sorted_targets.get(chrom)
            if not positions:
                continue
            fields = line.rstrip("\r\n").split("\t")
            pos = int(fields[1])
            if pos > positions[-1]:
                continue
            match = END_RE.search(fields[7])
            end = int(match.group(1)) if match else pos + max(len(fields[3]), 1) - 1
            if end < positions[0]:
                continue
            lo = bisect.bisect_left(positions, pos)
            if lo >= len(positions) or positions[lo] > end:
                continue
            record = Record(fields, end, col)
            for target in positions[lo:bisect.bisect_right(positions, end)]:
                found[(chrom, target)].append(record)
    return found


def _primary(records: List[Record], target: int) -> Tuple[Optional[Record], List[Record]]:
    """Variant record starting at target > block starting at/covering target > any spanning record."""
    starting_variant = [r for r in records if r.pos == target and not r.is_block]
    blocks = [r for r in records if r.is_block]
    if starting_variant:
        primary = starting_variant[0]
    elif blocks:
        primary = blocks[0]
    elif records:
        primary = records[0]
    else:
        return None, []
    return primary, [r for r in records if r is not primary]


def _called_base(record: Record, target: int, ref: str) -> str:
    indexes = record.gt_indexes()
    if not indexes or any(i is None for i in indexes):
        return "N"
    bases = []
    for i in indexes:
        base = record.base_at(i, target, ref)  # type: ignore[arg-type]
        bases.append(base if base is not None else "?")
    unique = sorted(set(bases), key=bases.index)
    return unique[0] if len(unique) == 1 else "het:" + "/".join(unique)


def _reads_for_base(record: Record, counts: Optional[List[Optional[int]]], base: str, target: int,
                    ref: str) -> str:
    if counts is None or base in ("", "N"):
        return ""
    total = 0
    matched = False
    for i, count in enumerate(counts):
        if record.base_at(i, target, ref) == base and count is not None:
            total += count
            matched = True
    return str(total) if matched else "0"


def _allele_depths(record: Record, counts: Optional[List[Optional[int]]], target: int, ref: str) -> str:
    if counts is None:
        return ""
    parts = []
    for i, count in enumerate(counts):
        base = record.base_at(i, target, ref)
        label = base if base not in (None, "") else record.alleles[i]
        parts.append("{}={}".format(label, "." if count is None else count))
    return ",".join(parts)


def _overlap_text(records: List[Record]) -> str:
    return "; ".join("{} GT={}".format(r.describe(), r.fmt.get("GT", ".")) for r in records)


def assess(called: str, gq: Optional[float], depth: Optional[float], ref: str, myco_call: str,
           corgi_call: str, record_type: str, min_gq: int) -> str:
    if depth is not None and depth == 0:
        return "no_coverage"
    if called in ("*", "-"):
        return "within_deletion"
    if called == "N" or called.startswith("het:") or called in ("?", "<NON_REF>"):
        return "no_genotype" if called == "N" else "ambiguous_genotype"
    if gq is not None and gq < min_gq:
        return "low_confidence_{}".format("ref" if called == ref else "alt")
    if called == myco_call and called == corgi_call:
        return "supports_both"
    if called == myco_call:
        return "supports_mycosnp"
    if called == corgi_call:
        return "supports_corgisnps"
    return "supports_neither"


def evidence_for(records: List[Record], target: int, ref: str, myco_call: str, corgi_call: str,
                 min_gq: int, absent_means_ref: bool) -> Dict[str, str]:
    out = OrderedDict((k, "") for k in EVIDENCE_FIELDS)  # type: Dict[str, str]
    primary, others = _primary(records, target)
    if primary is None:
        out["status"] = "no_record"
        if absent_means_ref:
            # A variant-only VCF with no record here means the caller did not call a variant.
            out["called_base"] = ref
            out["assessment"] = assess(ref, None, None, ref, myco_call, corgi_call, "", min_gq) + "_by_absence"
        else:
            out["assessment"] = "not_covered_by_gvcf"
        return out

    if primary.is_block:
        record_type = "reference_block"
    elif primary.pos == target:
        record_type = "variant"
    else:
        record_type = "spanning"
    called = _called_base(primary, target, ref)
    counts = primary.allele_counts()
    depth = primary.depth()
    gq_raw = primary.fmt.get("GQ", primary.fmt.get("RGQ"))
    gq = _num(gq_raw) if gq_raw not in (None, ".") else None

    out["status"] = "record"
    out["record_type"] = record_type
    out["record"] = primary.describe()
    out["filter"] = primary.filter
    out["qual"] = primary.qual
    out["gt"] = primary.fmt.get("GT", "")
    out["called_base"] = called
    out["depth"] = _fmt_num(depth)
    out["min_depth"] = primary.fmt.get("MIN_DP", "")
    out["allele_depths"] = _allele_depths(primary, counts, target, ref)
    out["reads_mycosnp_base"] = _reads_for_base(primary, counts, myco_call, target, ref)
    out["reads_corgisnps_base"] = _reads_for_base(primary, counts, corgi_call, target, ref)
    called_reads = _reads_for_base(primary, counts, called, target, ref)
    usable = [c for c in (counts or []) if c is not None]
    if called_reads and sum(usable):
        out["allele_fraction_called"] = "{:.3f}".format(int(called_reads) / float(sum(usable)))
    out["gq"] = _fmt_num(gq)
    out["likelihoods"] = primary.fmt.get("PL", primary.fmt.get("GL", ""))
    out["mapping_quality"] = primary.mapping_quality(called not in (ref, "N"))
    out["strand_counts"] = primary.strand_counts()
    out["other"] = primary.other()
    out["overlapping"] = _overlap_text(others)
    out["assessment"] = assess(called, gq, depth, ref, myco_call, corgi_call, record_type, min_gq)
    if record_type == "spanning" and out["assessment"].startswith("supports"):
        out["assessment"] += "_spanning_record"
    # A deletion called upstream that removes this base outweighs a reference block here.
    if any(_called_base(r, target, ref) in ("-", "*") for r in others if not r.is_block):
        out["assessment"] = "within_called_deletion"
    return out


def describe_evidence(label: str, ev: Dict[str, str]) -> str:
    """One readable phrase per pipeline for the summary column."""
    if ev["status"] in ("no_vcf", "wrong_reference", "unreadable"):
        return "{}: {}".format(label, ev["assessment"])
    if ev["status"] == "no_record":
        return "{}: no record ({})".format(label, ev["assessment"])
    parts = ["{} {}".format(ev["record_type"].replace("_", " "), ev["called_base"])]
    if ev["gq"]:
        parts.append("GQ={}".format(ev["gq"]))
    if ev["depth"]:
        parts.append("DP={}".format(ev["depth"]))
    if ev["allele_depths"]:
        parts.append("AD[{}]".format(ev["allele_depths"]))
    if ev["mapping_quality"]:
        parts.append("MQ {}".format(ev["mapping_quality"]))
    if ev["overlapping"]:
        parts.append("+{} overlapping record(s)".format(len(ev["overlapping"].split("; "))))
    return "{}: {} -> {}".format(label, " ".join(parts), ev["assessment"])


def unavailable(status: str, reason: str) -> Dict[str, str]:
    out = OrderedDict((k, "") for k in EVIDENCE_FIELDS)  # type: Dict[str, str]
    out["status"] = status
    out["assessment"] = reason
    return out


# ---------------------------------------------------------------------------
# Callability mask (MycoSNP gVCF -> positions where MycoSNP's call should be N)
# ---------------------------------------------------------------------------

def _merge(intervals: List[List[int]]) -> Tuple[List[int], List[int]]:
    """Sort and merge [start, end] intervals (adjacent ones too); return (starts, ends)."""
    starts, ends = [], []  # type: List[int], List[int]
    for start, end in sorted(intervals):
        if ends and start <= ends[-1] + 1:
            if end > ends[-1]:
                ends[-1] = end
        else:
            starts.append(start)
            ends.append(end)
    return starts, ends


class CallableMask(object):
    """Per-sample callable/uncallable intervals read from a gVCF.

    A position is masked (MycoSNP call treated as N) when any gVCF record covering it is
    uncallable, or when no record covers it at all. A record is uncallable when:
      * its genotype is missing ('.', './.') or is the symbolic <NON_REF> / '*' allele;
      * its depth is below min_depth (reference blocks: MIN_DP by default, see block_depth;
        variant records: FORMAT DP, else the sum of AD; missing depth counts as 0);
      * its GQ is below min_gq (records without GQ are not judged on GQ).
    Bases removed by a called deletion are also masked: they are not SNP calls."""

    def __init__(self, path: str, min_depth: int, min_gq: int, block_depth: str = "min"):
        self.path = path
        self.min_depth = min_depth
        self.min_gq = min_gq
        self.block_depth = block_depth
        self.good = {}  # type: Dict[str, Tuple[List[int], List[int]]]
        self.bad = {}  # type: Dict[str, Tuple[List[int], List[int]]]
        self.records = 0
        self.uncallable_records = defaultdict(int)  # type: Dict[str, int]

    @classmethod
    def from_vcf(cls, vcf: SampleVcf, sample_names: Sequence[str], min_depth: int, min_gq: int,
                 block_depth: str = "min") -> "CallableMask":
        mask = cls(vcf.path, min_depth, min_gq, block_depth)
        col = 9 + vcf.column_for(sample_names)
        good, bad = defaultdict(list), defaultdict(list)  # type: Dict[str, List[List[int]]], Dict[str, List[List[int]]]
        with open_text(vcf.path) as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) <= col:
                    continue
                mask.records += 1
                chrom, pos, ref = fields[0], int(fields[1]), fields[3]
                alts = fields[4].split(",") if fields[4] not in ("", ".") else []
                end_match = END_RE.search(fields[7])
                is_block = end_match is not None and all(a in NON_REF_ALLELES for a in alts)
                end = int(end_match.group(1)) if end_match else pos + max(len(ref), 1) - 1
                fmt = dict(zip(fields[8].split(":"), fields[col].split(":")))
                reason = mask._uncallable_reason(fmt, ref, alts, is_block)
                if reason:
                    mask.uncallable_records[reason] += 1
                target = bad if reason else good
                if is_block or end == pos:
                    target[chrom].append([pos, end])
                    continue
                # Multi-base variant record: the first base takes the record's status; the rest
                # are masked when the called allele deletes or rewrites them with a different length.
                target[chrom].append([pos, pos])
                alleles = [ref] + alts
                called = [int(i) for i in re.split(r"[/|]", fmt.get("GT", ".")) if i.isdigit()]
                same_length = all(i < len(alleles) and len(alleles[i]) == len(ref) for i in called)
                (target if same_length else bad)[chrom].append([pos + 1, end])
        mask.good = {c: _merge(v) for c, v in good.items()}
        mask.bad = {c: _merge(v) for c, v in bad.items()}
        return mask

    def _uncallable_reason(self, fmt: Dict[str, str], ref: str, alts: List[str], is_block: bool) -> str:
        gt = fmt.get("GT", ".")
        parts = re.split(r"[/|]", gt)
        if not gt or any(not p.isdigit() for p in parts):
            return "no_genotype"
        alleles = [ref] + alts
        for p in parts:
            i = int(p)
            if i >= len(alleles) or alleles[i] in NON_REF_ALLELES or alleles[i] == "*":
                return "no_genotype"
        if is_block and self.block_depth == "min" and fmt.get("MIN_DP", ".") != ".":
            depth = _num(fmt["MIN_DP"])
        elif fmt.get("DP", ".") != ".":
            depth = _num(fmt["DP"])
        elif fmt.get("AD", ".") != ".":
            depth = float(sum(int(x) for x in fmt["AD"].split(",") if x.isdigit()))
        else:
            depth = None
        if depth is None or depth < self.min_depth:
            return "low_depth"
        gq = fmt.get("GQ", fmt.get("RGQ", "."))
        if gq != "." and _num(gq) is not None and _num(gq) < self.min_gq:  # type: ignore[operator]
            return "low_gq"
        return ""

    def contigs(self) -> Set[str]:
        return set(self.good) | set(self.bad)

    def to_json(self) -> dict:
        return {"records": self.records, "uncallable": dict(self.uncallable_records),
                "good": self.good, "bad": self.bad}

    @classmethod
    def from_json(cls, path: str, data: dict, min_depth: int, min_gq: int, block_depth: str) -> "CallableMask":
        mask = cls(path, min_depth, min_gq, block_depth)
        mask.records = data["records"]
        mask.uncallable_records.update(data["uncallable"])
        mask.good = {c: (v[0], v[1]) for c, v in data["good"].items()}
        mask.bad = {c: (v[0], v[1]) for c, v in data["bad"].items()}
        return mask

    def cursor(self) -> "MaskCursor":
        return MaskCursor(self)

    def describe(self) -> str:
        reasons = ", ".join("{} {}".format(v, k) for k, v in sorted(self.uncallable_records.items()))
        return "{} records; uncallable: {}".format(self.records, reasons or "none")


class MaskCursor(object):
    """Answers 'is this position masked?' for positions streamed in coordinate order.

    It remembers the run [lo, hi] of positions sharing the last answer, so a lookup is a
    couple of comparisons except at run boundaries."""

    INF = float("inf")

    def __init__(self, mask: CallableMask):
        self.mask = mask
        self.chrom = None  # type: Optional[str]
        self.lo = 1
        self.hi = 0
        self.masked = True

    def is_masked(self, chrom: str, pos: int) -> bool:
        if chrom != self.chrom or pos > self.hi or pos < self.lo:
            self._seek(chrom, pos)
        return self.masked

    def _seek(self, chrom: str, pos: int) -> None:
        self.chrom = chrom
        self.lo = pos
        g_starts, g_ends = self.mask.good.get(chrom, ([], []))
        b_starts, b_ends = self.mask.bad.get(chrom, ([], []))
        bi = bisect.bisect_left(b_ends, pos)
        next_bad = b_starts[bi] if bi < len(b_starts) else self.INF
        if next_bad <= pos:  # inside an uncallable interval
            self.masked, self.hi = True, b_ends[bi]
            return
        gi = bisect.bisect_left(g_ends, pos)
        next_good = g_starts[gi] if gi < len(g_starts) else self.INF
        if next_good <= pos:  # callable, until the interval ends or an uncallable one starts
            self.masked, self.hi = False, min(g_ends[gi], next_bad - 1)
        else:  # not covered by the gVCF
            self.masked, self.hi = True, min(next_good, next_bad) - 1
