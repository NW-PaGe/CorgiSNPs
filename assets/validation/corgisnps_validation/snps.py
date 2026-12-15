"""MycoSNP VCF conversion, CorgiSNPs full.csv routing and the genome-wide SNP comparison engine.

The per-position rules (call normalisation, FILTER parsing, difference classification) come from
the upstream compare_mycosnp_corgisnps.py, loaded at run time, so both tools apply identical rules.
"""

import csv
import gzip
import itertools
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Set, Tuple

from .cache import Cache, cache_key, file_stamp
from .common import (LOG, is_gzip, load_module, open_text, peek_header_and_first_chrom, read_fasta_contigs,
                     read_table, require_columns, vcf_sample_names)
from .samples import SampleLinker, assigned, normalize_clade

CONVERTER_NAME = "vcfSnpsToFasta_genomewide_fullcsv.py"
COMPARER_NAME = "compare_mycosnp_corgisnps.py"
SNP_COUNT_KEYS = (
    "positions_compared",
    "positions_skipped_N",
    "positions_excluded_ambiguous_reference",
    "alt_sites_compared",
    "concordant_alt",
    "a_alt_only",
    "b_alt_only",
    "different_alt_alleles",
    "total_differences",
)
MYCO_REF_COLUMN = "REF"  # reference-base column of converted MycoSNP CSVs
DETAIL_FIELDS = ["component", "comparison_id", "sample_a", "sample_b", "chrom", "pos", "difference_type",
                 "filter_a", "filter_b", "ref", "call_a", "call_b"]


# ---------------------------------------------------------------------------
# Wide CSVs and clade sets
# ---------------------------------------------------------------------------

class WideCsv:
    """A CHROM,POS,FILTER,<ref>,<samples...> file (CorgiSNPs full.csv or converted MycoSNP VCF)."""

    def __init__(self, path: str):
        self.path = path
        header, self.first_chrom = peek_header_and_first_chrom(path)
        non_meta = [c for c in header if c not in ("CHROM", "POS", "FILTER")]
        self.ref_column = non_meta[0] if non_meta else None
        self.samples = non_meta[1:]
        self.clade_set = None  # type: Optional[CladeSet]

    @property
    def reference_label(self) -> str:
        return self.clade_set.clade if self.clade_set else "unassigned({})".format(self.first_chrom)


class CladeSet:
    """One clade's MycoSNP variant input: its finalfiltered VCF and the reference it was called on."""

    def __init__(self, clade_raw: str, vcf: str, reference: str, build_path: Optional[str] = None):
        self.clade = normalize_clade(clade_raw) or clade_raw.strip()
        self.vcf = vcf
        self.reference = reference
        self.build_path = build_path  # where to keep the converted CSV (default: the cache)
        self.contigs = set(read_fasta_contigs(reference))
        self.myco_csv = None  # type: Optional[WideCsv]
        self.corgi_full = []  # type: List[WideCsv]
        self.error = None  # type: Optional[str]
        try:
            self.vcf_samples = vcf_sample_names(vcf)  # type: List[str]
        except (OSError, ValueError) as error:
            self.vcf_samples = []
            self.error = "unreadable VCF: {}".format(error)
            LOG.error("%s MycoSNP VCF %s is unreadable (%s)", self.clade, vcf, error)

    @property
    def slug(self) -> str:
        return re.sub(r"[^A-Za-z0-9]+", "_", self.clade).strip("_")


def load_clade_sets(cli_sets: Optional[List[List[str]]], manifest: Optional[str],
                    discovered: Optional[List[Tuple[str, str, str, Optional[str]]]] = None) -> List[CladeSet]:
    """Clade-specific MycoSNP inputs from --myco-variants, a manifest (clade,vcf,reference) and/or the
    truth-dataset layout (`discovered`: clade, vcf, reference, build path)."""
    specs = [tuple(s) + (None,) for s in (cli_sets or [])]
    if manifest:
        rows = read_table(manifest)
        require_columns(rows, ("clade", "vcf", "reference"), manifest)
        base = os.path.dirname(os.path.abspath(manifest))
        for row in rows:
            if row["clade"]:
                specs.append((row["clade"], os.path.join(base, row["vcf"]), os.path.join(base, row["reference"]), None))
    specs.extend(discovered or [])
    sets = []  # type: List[CladeSet]
    for clade, vcf, reference, build_path in specs:
        for path in (vcf, reference):
            if not os.path.isfile(path):
                raise SystemExit("Not found for {}: {}".format(clade, path))
        new = CladeSet(clade, vcf, reference, build_path)
        for other in sets:
            if other.clade == new.clade:
                raise SystemExit("{} was given more than once".format(new.clade))
            if other.contigs & new.contigs:
                raise SystemExit("References for {} and {} share contig names; files cannot be routed "
                                 "to a clade".format(other.clade, new.clade))
        sets.append(new)
        LOG.info("MycoSNP %s: VCF %s, reference %s (%d contigs)", new.clade, vcf, reference, len(new.contigs))
    return sets


def assign_references(corgi_full: List[WideCsv], clade_sets: List[CladeSet]) -> None:
    """Attach each CorgiSNPs full.csv to the clade whose reference contains its contigs."""
    for wide in corgi_full:
        hits = [s for s in clade_sets if wide.first_chrom in s.contigs]
        if hits:
            wide.clade_set = hits[0]
            hits[0].corgi_full.append(wide)
            LOG.info("%s is on the %s reference (%d samples)", wide.path, hits[0].clade, len(wide.samples))
        else:
            LOG.warning("%s (first contig %r) matches no contig in any MycoSNP reference (%s); "
                        "it is used for precision only. Check that the CorgiSNPs and MycoSNP references "
                        "use the same contig names.", wide.path, wide.first_chrom,
                        "; ".join("{}: {}".format(s.clade, ", ".join(sorted(s.contigs)[:3]) +
                                                  (", ..." if len(s.contigs) > 3 else ""))
                                  for s in clade_sets))


# ---------------------------------------------------------------------------
# MycoSNP VCF -> wide CSV (cached)
# ---------------------------------------------------------------------------

def _decompress_if_needed(path: str, dest_dir: str, label: str) -> str:
    if not is_gzip(path):
        return path
    base = os.path.basename(path)
    out = os.path.join(dest_dir, "{}_{}".format(label, base[:-3] if base.endswith(".gz") else base))
    LOG.info("Decompressing %s -> %s", path, out)
    with gzip.open(path, "rb") as src, open(out, "wb") as dst:
        shutil.copyfileobj(src, dst)
    return out


def _run_converter(converter: str, vcf: str, reference: str, ref_column: str, max_amb: int, min_depth: int,
                   out_csv: str) -> None:
    """Mirror run_mycosnp_vs_corgisnps.py: decompress, then run the converter."""
    with tempfile.TemporaryDirectory(prefix="validate_corgisnps_") as tmp:
        cmd = [sys.executable, converter, _decompress_if_needed(vcf, tmp, "vcf"),
               "--reference", _decompress_if_needed(reference, tmp, "reference"),
               "--max_amb_samples", str(max_amb), "--min_depth", str(min_depth),
               "--reference-column-name", ref_column]
        LOG.info("Running: %s", " ".join(cmd))
        with open(out_csv, "w") as out:
            subprocess.run(cmd, check=True, stdout=out)


def _build_record(path: str) -> str:
    return path + ".build.json"


def _is_built(path: str, key: str) -> bool:
    try:
        return os.path.isfile(path) and Cache.read_json(_build_record(path)).get("key") == key
    except (OSError, ValueError):
        return False


def prepare_myco_csvs(clade_sets: List[CladeSet], converter: str, cache: Cache, min_depth: int,
                      build_all: bool = False) -> None:
    """Convert each clade's VCF against its own reference (upstream converter, max_amb_samples =
    floor(10% of the VCF's samples), min 1, reference column "REF").

    The result goes to the clade's build_path (truth-dataset layout) or the cache. It is rebuilt only
    when its build record shows a different VCF, reference, converter or setting. Clades without a
    CorgiSNPs full.csv are skipped unless build_all is set."""
    vcftools = os.path.join(os.path.dirname(converter), "vcfTools.py")
    for clade_set in clade_sets:
        if clade_set.error:
            continue
        if not clade_set.corgi_full and not build_all:
            clade_set.error = ("not converted: no --corgi-full file is on the {} reference "
                               "(contig names did not match)".format(clade_set.clade))
            LOG.warning("No CorgiSNPs full.csv is on the %s reference; %s not converted",
                        clade_set.clade, clade_set.vcf)
            continue
        try:
            if not clade_set.vcf_samples:
                raise SystemExit("VCF has no samples: {}".format(clade_set.vcf))
            max_amb = max(1, math.floor(len(clade_set.vcf_samples) * 0.1))
            key = cache_key("mycosnp_full", file_stamp(clade_set.vcf), file_stamp(clade_set.reference),
                            file_stamp(converter), file_stamp(vcftools) if os.path.isfile(vcftools) else None,
                            MYCO_REF_COLUMN, max_amb, min_depth)
            out_csv = clade_set.build_path or cache.path("mycosnp_full", clade_set.slug, key, ".csv")
            if _is_built(out_csv, key):
                LOG.info("Reusing %s MycoSNP conversion %s", clade_set.clade, out_csv)
            else:
                LOG.info("Converting %s (%d samples, max_amb_samples=%d, min_depth=%d) -> %s", clade_set.vcf,
                         len(clade_set.vcf_samples), max_amb, min_depth, out_csv)
                os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
                with cache.writing(out_csv) as tmp:
                    _run_converter(converter, clade_set.vcf, clade_set.reference, MYCO_REF_COLUMN, max_amb,
                                   min_depth, tmp)
                    if WideCsv(tmp).first_chrom not in clade_set.contigs:
                        raise ValueError("{} does not start on a {} reference contig".format(
                            out_csv, clade_set.clade))
                cache.write_json(_build_record(out_csv), {
                    "key": key, "clade": clade_set.clade, "vcf": clade_set.vcf, "reference": clade_set.reference,
                    "samples": len(clade_set.vcf_samples), "max_amb_samples": max_amb, "min_depth": min_depth})
            wide = WideCsv(out_csv)
        except (subprocess.CalledProcessError, OSError, ValueError, SystemExit) as error:
            clade_set.error = "conversion failed: {}".format(error)
            LOG.error("%s MycoSNP VCF unusable (%s); its samples are reported as missing", clade_set.clade, error)
            continue
        wide.clade_set = clade_set
        clade_set.myco_csv = wide


# ---------------------------------------------------------------------------
# Comparison planning
# ---------------------------------------------------------------------------

@dataclass(eq=False)
class SnpComparison:
    """One sample-vs-sample comparison between column `col_a` of file A and `col_b` of file B.

    File A is MycoSNP for accuracy (CorgiSNPs replicate A for precision); file B is CorgiSNPs."""
    comp_id: str
    component: str
    col_a: str
    col_b: str
    counts: Dict[str, int] = field(default_factory=lambda: dict.fromkeys(SNP_COUNT_KEYS, 0))
    genome_positions: int = 0
    status: str = "pending"
    collect: bool = False  # keep each difference for the evidence report
    differences: List[tuple] = field(default_factory=list)  # (chrom, pos, ref, call_a, call_b, kind, filt_a, filt_b)
    # gVCF callability mask for file A (MycoSNP): masked positions are treated as N.
    mask: Optional[object] = None  # vcf.MaskCursor
    mask_status: str = ""  # "" = masking not requested
    mask_detail: str = ""
    masked_positions: int = 0
    masked_alt_b: int = 0  # masked positions where file B had an alt call

    def reset(self) -> None:
        self.counts = dict.fromkeys(SNP_COUNT_KEYS, 0)
        self.genome_positions = self.masked_positions = self.masked_alt_b = 0
        self.differences = []


def plan_snp_comparisons(acc_rows, prec_rows, corgi_full: List[WideCsv], clade_sets: List[CladeSet],
                         myco_clades: Dict[str, str], linker: SampleLinker):
    """Return {(path_a, path_b, component): [(row_index, SnpComparison)]}.

    A comparison is only made between files on the same clade reference."""
    corgi_index = {}  # type: Dict[str, WideCsv]
    for wide in corgi_full:
        for sample in wide.samples:
            if sample in corgi_index:
                LOG.warning("Sample %s in multiple full.csv files (%s, %s); using the first",
                            sample, corgi_index[sample].path, wide.path)
                continue
            corgi_index[sample] = wide

    # VCF membership comes straight from each VCF header, so it does not depend on conversion.
    vcf_index = defaultdict(list)  # type: Dict[str, List[Tuple[CladeSet, str]]]
    unlinked_vcf_names = []  # type: List[Tuple[CladeSet, str]]
    for clade_set in clade_sets:
        for column in clade_set.vcf_samples:
            base = linker.link(column)
            if base is not None:
                vcf_index[base].append((clade_set, column))
            else:
                unlinked_vcf_names.append((clade_set, column))
    for base, hits in vcf_index.items():
        if len(hits) > 1:
            LOG.warning("%s is in the MycoSNP VCFs for %s", base, ", ".join(s.clade for s, _ in hits))
        truth = normalize_clade(myco_clades.get(base))
        for clade_set, _ in hits:
            if truth and truth != clade_set.clade:
                LOG.warning("%s is in the %s MycoSNP VCF but MycoSNP's summary calls it %s",
                            base, clade_set.clade, truth)

    def similar_vcf_names(sample: str) -> str:
        low = sample.lower()
        near = ["{} ({})".format(col, s.clade) for s, col in unlinked_vcf_names
                if low in col.lower() or col.lower() in low]
        return "; similar unlinked VCF names: " + ", ".join(near[:5]) if near else ""

    groups = defaultdict(list)
    for i, row in enumerate(acc_rows):
        if not assigned(row, "snps"):
            row["snp_status"] = "not_assigned"
            continue
        if row.get("evaluated") != "TRUE":
            continue
        sample = row["sample"]
        corgi_wide = corgi_index.get(row["corgisnps_sample"])
        if corgi_wide is None:
            row["snp_status"] = "missing_corgisnps_full_csv_column"
            row["snp_detail"] = "{} not in any --corgi-full file".format(row["corgisnps_sample"])
            continue
        row["snp_reference"] = corgi_wide.reference_label
        hits = vcf_index.get(sample, [])
        corgi_set = corgi_wide.clade_set
        if not hits and corgi_set is not None and corgi_set.error and not corgi_set.vcf_samples:
            row["snp_status"] = "mycosnp_vcf_unavailable"
            row["snp_detail"] = "{}: {}".format(corgi_set.clade, corgi_set.error)
            continue
        if not hits:
            row["snp_status"] = "sample_not_in_mycosnp_vcfs"
            row["snp_detail"] = ("no MycoSNP variant inputs given" if not clade_sets else
                                 "{} not in the #CHROM header of any MycoSNP VCF{}".format(
                                     sample, similar_vcf_names(sample)))
            continue
        if corgi_set is None:
            row["snp_status"] = "corgisnps_reference_not_in_mycosnp_sets"
            row["snp_detail"] = ("{} is in the MycoSNP {} VCF, but its CorgiSNPs full.csv ({}, first contig {!r}) "
                                 "matches no MycoSNP reference contig".format(
                                     sample, "/".join(s.clade for s, _ in hits), corgi_wide.path,
                                     corgi_wide.first_chrom))
            continue
        match = [(s, col) for s, col in hits if s is corgi_set]
        if not match:
            row["snp_status"] = "reference_mismatch: corgisnps={} mycosnp={}".format(
                corgi_set.clade, "/".join(s.clade for s, _ in hits))
            continue
        clade_set, myco_col = match[0]
        if clade_set.myco_csv is None:
            row["snp_status"] = "mycosnp_vcf_unavailable"
            row["snp_detail"] = "{}: {}".format(clade_set.clade, clade_set.error or "not converted")
            continue
        if myco_col not in clade_set.myco_csv.samples:
            row["snp_status"] = "mycosnp_vcf_unavailable"
            row["snp_detail"] = "{} missing from {}; rerun without --reuse-converted".format(
                myco_col, clade_set.myco_csv.path)
            continue
        # MycoSNP (truth) is file A, CorgiSNPs is file B - same orientation as the upstream script.
        comp = SnpComparison("acc{}".format(i), "accuracy", myco_col, row["corgisnps_sample"])
        groups[(clade_set.myco_csv.path, corgi_wide.path, "accuracy")].append((i, comp))

    for i, row in enumerate(prec_rows):
        if not assigned(row, "snps"):
            row["snp_status"] = "not_assigned"
            continue
        if row.get("evaluated") != "TRUE":
            continue
        wa = corgi_index.get(row["replicate_a"])
        wb = corgi_index.get(row["replicate_b"])
        if wa is None or wb is None:
            row["snp_status"] = "missing_corgisnps_full_csv_column"
            absent = [n for n, w in ((row["replicate_a"], wa), (row["replicate_b"], wb)) if w is None]
            row["snp_detail"] = "{} not in any --corgi-full file".format(", ".join(absent))
            continue
        same_reference = (wa.clade_set is wb.clade_set if (wa.clade_set or wb.clade_set)
                          else wa.first_chrom == wb.first_chrom)
        if not same_reference:
            row["snp_reference"] = "{}|{}".format(wa.reference_label, wb.reference_label)
            row["snp_status"] = "replicates_on_different_references"
            continue
        row["snp_reference"] = wa.reference_label
        comp = SnpComparison("prec{}".format(i), "precision", row["replicate_a"], row["replicate_b"])
        groups[(wa.path, wb.path, "precision")].append((i, comp))
    return groups


# ---------------------------------------------------------------------------
# Comparison engine
# ---------------------------------------------------------------------------

class SnpCompareError(Exception):
    pass


class SnpEngine:
    """Streams file pairs and applies the upstream compare_mycosnp_corgisnps.py rules."""

    def __init__(self, upstream, progress_every: int, details_writer=None):
        self.up = upstream
        self.progress_every = progress_every
        self.details = details_writer

    def run_group(self, path_a: str, path_b: str, force_n_a: str, force_n_b: str,
                  comparisons: List[SnpComparison]) -> None:
        try:
            self._run(path_a, path_b, force_n_a, force_n_b, comparisons)
            for comp in comparisons:
                comp.status = "ok"
        except (SnpCompareError, ValueError) as error:
            LOG.error("SNP comparison %s vs %s failed: %s", path_a, path_b, error)
            for comp in comparisons:
                comp.status = "error: {}".format(error)
                comp.reset()

    def _run(self, path_a, path_b, force_n_a, force_n_b, comparisons):
        up = self.up
        same_file = os.path.realpath(path_a) == os.path.realpath(path_b)
        LOG.info("Comparing SNPs: %s vs %s (%d comparison(s))", path_a, path_b, len(comparisons))

        handle_a = open_text(path_a)
        handle_b = handle_a if same_file else open_text(path_b)
        try:
            reader_a = csv.reader(handle_a)
            header_a = next(reader_a, None)
            if same_file:
                reader_b, header_b = reader_a, header_a
            else:
                reader_b = csv.reader(handle_b)
                header_b = next(reader_b, None)
            if header_a is None or header_b is None:
                raise SnpCompareError("empty input")

            up.require_header_columns(header_a, path_a)
            up.require_header_columns(header_b, path_b)
            ref_col_a, _ = up.get_ref_and_sample_columns(header_a, path_a)
            ref_col_b, _ = up.get_ref_and_sample_columns(header_b, path_b)
            if ref_col_a != ref_col_b:
                # Names differ when MycoSNP conversions are built independently of CorgiSNPs (column
                # "REF"); the reference itself is still checked base by base on every row below.
                LOG.info("Reference columns are named %r and %r; comparing by coordinate and reference base",
                         ref_col_a, ref_col_b)

            idx_a = up.index_by_column(header_a)
            idx_b = up.index_by_column(header_b)
            for comp in comparisons:
                if comp.col_a not in idx_a:
                    raise SnpCompareError("{} not in {}".format(comp.col_a, path_a))
                if comp.col_b not in idx_b:
                    raise SnpCompareError("{} not in {}".format(comp.col_b, path_b))

            chrom_a, pos_a, filt_a, ref_a = (idx_a[c] for c in ("CHROM", "POS", "FILTER", ref_col_a))
            chrom_b, pos_b, filt_b, ref_b = (idx_b[c] for c in ("CHROM", "POS", "FILTER", ref_col_b))
            len_a, len_b = len(header_a), len(header_b)
            plan = [(idx_a[c.col_a], idx_b[c.col_b], c.counts, c) for c in comparisons]
            masked_plan = [(c.counts, c) for c in comparisons if c.mask is not None]

            if same_file:
                pairs = ((row, row) for row in reader_a)
            else:
                sentinel = object()
                pairs = itertools.zip_longest(reader_a, reader_b, fillvalue=sentinel)

            missing = up.MISSING_CALLS
            ambiguous = up.AMBIGUOUS_REFERENCE
            classify = up.classify_difference_from_normalized
            norm_call = up.normalize_call
            norm_filter = up.normalize_filter
            split_filter = up.split_filter_values
            difference_key = {"mycosnp_alt_only": "a_alt_only", "corgisnps_alt_only": "b_alt_only",
                              "different_alt_alleles": "different_alt_alleles"}

            rows = 0
            for row_number, (row_a, row_b) in enumerate(pairs, start=2):
                if not isinstance(row_a, list):
                    raise SnpCompareError("{} ended before {} (row {})".format(path_a, path_b, row_number))
                if not isinstance(row_b, list):
                    raise SnpCompareError("{} ended before {} (row {})".format(path_b, path_a, row_number))
                if len(row_a) != len_a or len(row_b) != len_b:
                    raise SnpCompareError("column count mismatch at row {}".format(row_number))

                chrom = row_a[chrom_a].strip()
                pos = row_a[pos_a].strip()
                if not same_file and (chrom != row_b[chrom_b].strip() or int(pos) != int(row_b[pos_b])):
                    raise SnpCompareError("coordinate mismatch at row {}: {}:{} vs {}:{}".format(
                        row_number, chrom, pos, row_b[chrom_b], row_b[pos_b]))
                ref = norm_call(row_a[ref_a])
                if not same_file and ref != norm_call(row_b[ref_b]):
                    raise SnpCompareError("reference base mismatch at {}:{}".format(chrom, pos))

                rows += 1
                if self.progress_every and rows % self.progress_every == 0:
                    LOG.info("  processed %d rows", rows)

                fa_raw = norm_filter(row_a[filt_a])
                fb_raw = fa_raw if same_file else norm_filter(row_b[filt_b])
                fa = split_filter(fa_raw)
                fb = fa if same_file else split_filter(fb_raw)

                if ambiguous in fa or ambiguous in fb:
                    for _, _, counts, _ in plan:
                        counts["positions_excluded_ambiguous_reference"] += 1
                    continue
                if force_n_a in fa or force_n_b in fb:
                    for _, _, counts, _ in plan:
                        counts["positions_skipped_N"] += 1
                    continue
                pos_i = int(pos) if masked_plan else 0
                if "constant" in fa and "constant" in fb:
                    for _, _, counts, _ in plan:
                        counts["positions_compared"] += 1
                    for counts, comp in masked_plan:
                        if comp.mask.is_masked(chrom, pos_i):
                            counts["positions_compared"] -= 1
                            counts["positions_skipped_N"] += 1
                            comp.masked_positions += 1
                    continue

                for ia, ib, counts, comp in plan:
                    call_a = norm_call(row_a[ia])
                    call_b = norm_call(row_b[ib])
                    if comp.mask is not None and comp.mask.is_masked(chrom, pos_i):
                        # MycoSNP's gVCF has too few reads or no genotype here: treat its call as N.
                        counts["positions_skipped_N"] += 1
                        comp.masked_positions += 1
                        if call_b not in missing and call_b != ref and ref not in missing:
                            comp.masked_alt_b += 1
                        continue
                    if call_a in missing or call_b in missing:
                        counts["positions_skipped_N"] += 1
                        continue
                    counts["positions_compared"] += 1
                    alt_a = call_a != ref and ref not in missing
                    alt_b = call_b != ref and ref not in missing
                    if not (alt_a or alt_b):
                        continue
                    counts["alt_sites_compared"] += 1
                    difference = classify(ref, call_a, call_b)
                    if difference is None:
                        counts["concordant_alt"] += 1
                        continue
                    counts[difference_key[difference]] += 1
                    counts["total_differences"] += 1
                    if comp.collect:
                        comp.differences.append((chrom, int(pos), ref, call_a, call_b,
                                                 difference_key[difference], fa_raw, fb_raw))
                    if self.details is not None:
                        self.details.writerow({
                            "component": comp.component, "comparison_id": comp.comp_id,
                            "sample_a": comp.col_a, "sample_b": comp.col_b,
                            "chrom": chrom, "pos": pos, "difference_type": difference_key[difference],
                            "filter_a": fa_raw, "filter_b": fb_raw, "ref": ref,
                            "call_a": call_a, "call_b": call_b,
                        })
            for comp in comparisons:
                comp.genome_positions = rows
            LOG.info("  done: %d rows", rows)
        finally:
            handle_a.close()
            if not same_file:
                handle_b.close()


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------

@dataclass
class SnpResults:
    accuracy: Dict[int, SnpComparison]  # accuracy row index -> comparison
    precision: Dict[int, SnpComparison]
    clade_sets: List[CladeSet]


# masker(comparisons, accuracy row indexes, reference contigs) gives accuracy comparisons a mask
Masker = Callable[[List[SnpComparison], List[int], Set[str]], None]


def run_snp_comparisons(acc_rows: List[Dict], prec_rows: List[Dict], corgi_full_paths: List[str],
                        clade_sets: List[CladeSet], myco_clades: Dict[str, str], linker: SampleLinker,
                        snpdists_dir: str, cache: Cache, min_depth: int, progress_every: int,
                        details_path: Optional[str], collect_differences: bool,
                        masker: Optional[Masker], build_all: bool = False) -> SnpResults:
    comparer = os.path.join(snpdists_dir, COMPARER_NAME)
    converter = os.path.join(snpdists_dir, CONVERTER_NAME)
    for needed in (comparer, converter):
        if not os.path.isfile(needed):
            raise SystemExit("Not found: {} (set --snpdists-dir)".format(needed))
    upstream = load_module(comparer, "compare_mycosnp_corgisnps")

    corgi_full = []  # type: List[WideCsv]
    for path in corgi_full_paths:
        try:
            corgi_full.append(WideCsv(path))
        except (OSError, ValueError) as error:
            LOG.error("Cannot read CorgiSNPs full.csv %s (%s); skipped", path, error)
    assign_references(corgi_full, clade_sets)
    prepare_myco_csvs(clade_sets, converter, cache, min_depth, build_all)

    results = SnpResults({}, {}, clade_sets)
    details_handle = open(details_path, "w", newline="") if details_path else None
    try:
        details_writer = None
        if details_handle is not None:
            details_writer = csv.DictWriter(details_handle, fieldnames=DETAIL_FIELDS)
            details_writer.writeheader()
        engine = SnpEngine(upstream, progress_every, details_writer)
        groups = plan_snp_comparisons(acc_rows, prec_rows, corgi_full, clade_sets, myco_clades, linker)
        for (path_a, path_b, component), items in groups.items():
            comps = [c for _, c in items]
            accuracy = component == "accuracy"
            for comp in comps:
                comp.collect = collect_differences and accuracy
            if accuracy and masker is not None:
                contigs = next((cs.contigs for cs in clade_sets
                                if cs.myco_csv is not None and cs.myco_csv.path == path_a), set())
                masker(comps, [i for i, _ in items], contigs)
            force_a = upstream.MYCO_FORCE_N_FILTER if accuracy else upstream.CORGI_FORCE_N_FILTER
            engine.run_group(path_a, path_b, force_a, upstream.CORGI_FORCE_N_FILTER, comps)
            target = results.accuracy if accuracy else results.precision
            for i, comp in items:
                comp.mask = None  # free the intervals
                target[i] = comp
    finally:
        if details_handle is not None:
            details_handle.close()
    return results
