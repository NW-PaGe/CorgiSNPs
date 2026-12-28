"""Sample key, sample-name linking, value normalisation and the summary/FKS1 loaders."""

import re
from collections import OrderedDict, defaultdict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set, Tuple

from .common import LOG, read_table, require_columns

COMPONENTS = ("accuracy", "precision")
ANALYSES = ("clade", "fks1", "snps")
ANALYSIS_ALIASES = {"clade": "clade", "subtype": "clade", "fks1": "fks1", "amr": "fks1",
                    "snps": "snps", "snp": "snps", "variants": "snps"}
HOTSPOTS = ("HS1", "HS2", "HS3")
LINK_SEPARATORS = ("-", "_", ".")
ROMAN = {1: "I", 2: "II", 3: "III", 4: "IV", 5: "V", 6: "VI", 7: "VII", 8: "VIII", 9: "IX", 10: "X"}

# CorgiSNPs summary columns
C_SAMPLE, C_QC, C_QC_REASON, C_CLADE, C_AMR = "sample", "qc_status", "qc_reason", "subtype", "amr_variants_target"
# MycoSNP summary / FKS1 columns
M_SAMPLE, M_CLADE = "Sample", "Subtype_Closest_Match"
F_SAMPLE, F_REGION, F_MUTATION = "sample_id", "region", "mutation"

# {sample: {component: {analyses}}}
Key = Dict[str, Dict[str, Set[str]]]


# ---------------------------------------------------------------------------
# Key
# ---------------------------------------------------------------------------

def _split_values(raw: str) -> Set[str]:
    return {p.strip().lower() for p in re.split(r"[;,|/ ]+", raw) if p.strip()}


def read_key(path: str) -> Key:
    """Read the sample key (sample, component, optional analyses).

    component is accuracy | precision | both (or 'accuracy;precision'); analyses is any of clade,
    fks1, snps (';'-separated) or 'all', blank = all. Rows for the same sample are combined per
    component, so different sample sets can be used per analysis."""
    rows = read_table(path)
    require_columns(rows, ("sample", "component"), path)
    has_analyses = bool(rows) and "analyses" in rows[0]
    key = OrderedDict()  # type: Key
    for line, row in enumerate(rows, start=2):
        sample = row["sample"]
        if not sample:
            continue
        components = _split_values(row["component"])
        if "both" in components:
            components = set(COMPONENTS)
        if not components or components - set(COMPONENTS):
            raise SystemExit("{}:{} invalid component {!r} for {}".format(path, line, row["component"], sample))

        raw_analyses = _split_values(row.get("analyses", "")) if has_analyses else set()
        if not raw_analyses or "all" in raw_analyses:
            analyses = set(ANALYSES)
        else:
            unknown = raw_analyses - set(ANALYSIS_ALIASES)
            if unknown:
                raise SystemExit("{}:{} invalid analyses {!r} for {} (use clade, fks1, snps or all)".format(
                    path, line, row["analyses"], sample))
            analyses = {ANALYSIS_ALIASES[a] for a in raw_analyses}

        entry = key.setdefault(sample, {})
        for component in components:
            entry.setdefault(component, set()).update(analyses)

    for component in COMPONENTS:
        LOG.info("Key %s samples: %s", component, ", ".join(
            "{} {}".format(sum(a in v.get(component, ()) for v in key.values()), a) for a in ANALYSES))
    return key


def key_wants(key: Key, component: str, analysis: str) -> bool:
    return any(analysis in c.get(component, ()) for c in key.values())


def analyses_label(analyses: Set[str]) -> str:
    return ";".join(a for a in ANALYSES if a in analyses)


def assigned(row: Dict, analysis: str) -> bool:
    return analysis in row.get("analyses", "").split(";")


# ---------------------------------------------------------------------------
# Sample linking
# ---------------------------------------------------------------------------

class SampleLinker:
    """Links names from any input to key samples: equal, or the key followed/preceded by - _ .
    (longest key wins), or via --sample-regex's (?P<sample>...) group. Case-insensitive fallback."""

    def __init__(self, key_samples: Iterable[str], regex: Optional[str] = None):
        self.keys = set(key_samples)
        self.regex = re.compile(regex) if regex else None
        if self.regex and "sample" not in self.regex.groupindex:
            raise SystemExit("--sample-regex must contain a named group (?P<sample>...)")
        self._cache = {}  # type: Dict[str, Optional[str]]

    def link(self, name: str) -> Optional[str]:
        if name not in self._cache:
            self._cache[name] = self._link(name)
        return self._cache[name]

    def _link(self, name: str) -> Optional[str]:
        name = name.strip()
        if name in self.keys:
            return name
        base = self._link_with(name, self.keys)
        if base is not None:
            return base
        lower = {k.lower(): k for k in self.keys}
        base = self._link_with(name.lower(), set(lower))
        if base is not None:
            LOG.info("Linked %r to key sample %r ignoring case", name, lower[base])
            return lower[base]
        return None

    def _link_with(self, name: str, keys: Set[str]) -> Optional[str]:
        if name in keys:
            return name
        if self.regex:
            match = self.regex.search(name)
            base = match.group("sample") if match else None
            if base is not None and base.lower() in keys and base not in keys:
                base = base.lower()
            return base if base in keys else None
        hits = sorted((k for k in keys
                       if any(name.startswith(k + s) or name.endswith(s + k) for s in LINK_SEPARATORS)),
                      key=len, reverse=True)
        if not hits:
            return None
        if len(hits) > 1 and len(hits[0]) == len(hits[1]):
            LOG.warning("Sample %r links ambiguously to %s; not linked", name, ", ".join(sorted(hits)))
            return None
        return hits[0]


# ---------------------------------------------------------------------------
# Value normalisation
# ---------------------------------------------------------------------------

def normalize_clade(value: Optional[str]) -> Optional[str]:
    """'Clade II', 'cladeII-GCF_003013715.1-B11220.fna.gz', 'clade 2' -> 'Clade II'."""
    if value is None:
        return None
    value = value.strip()
    if not value or value.upper() in {"NA", "N/A", "NONE", "NULL"}:
        return None
    match = re.search(r"clade[\s_\-]*([IVX]+|\d+)(?![A-Za-z0-9])", value, re.IGNORECASE)
    if not match:
        LOG.warning("Could not parse a clade from %r; comparing the raw value", value)
        return value
    token = match.group(1).upper()
    if token.isdigit():
        token = ROMAN.get(int(token), token)
    return "Clade {}".format(token)


def normalize_protein_change(value: str) -> str:
    value = value.strip()
    return "p." + value if value and not value.startswith("p.") else value


def is_synonymous(protein_change: str) -> bool:
    match = re.match(r"^p\.\(?([A-Za-z]{3})(\d+)([A-Za-z]{3}|=)\)?$", protein_change)
    return bool(match) and (match.group(3) == "=" or match.group(1).lower() == match.group(3).lower())


def parse_corgi_fks1(value: str) -> Set[str]:
    """'FKS1(HS1):p.Ser639Phe;FKS1(HS2):p.Arg1354His' -> {'p.Ser639Phe', 'p.Arg1354His'}."""
    mutations = set()
    for entry in value.split(";"):
        entry = entry.strip()
        if not entry:
            continue
        match = re.match(r"^([^():]+)\(([^)]*)\):(.+)$", entry)
        if not match:
            LOG.warning("Unrecognised amr_variants_target entry %r; ignored", entry)
            continue
        gene, region, mutation = match.groups()
        if gene.strip().upper() == "FKS1" and region.strip().upper() in HOTSPOTS:
            mutations.add(normalize_protein_change(mutation))
    return mutations


def myco_hotspot(region: str) -> Optional[str]:
    match = re.search(r"hs\s*_?([123])", region, re.IGNORECASE)
    return "HS" + match.group(1) if match else None


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------

@dataclass(eq=False)
class CorgiRecord:
    name: str
    base: Optional[str]
    qc_status: str
    qc_reason: str
    clade_raw: str
    fks1: Optional[Set[str]]
    source: str
    clade: Optional[str] = field(init=False)

    def __post_init__(self) -> None:
        self.clade = normalize_clade(self.clade_raw)

    def qc_passed(self, pass_values: Set[str]) -> bool:
        return self.qc_status.strip().upper() in pass_values


def load_corgi_summaries(paths: List[Tuple[str, str]], linker: SampleLinker
                         ) -> Tuple[Dict[str, List[CorgiRecord]], List[CorgiRecord]]:
    """Return ({key sample: [records]}, [every record, linked or not]).

    `paths` are (staged path, original location); results name the original location."""
    by_base = defaultdict(list)  # type: Dict[str, List[CorgiRecord]]
    all_records = []  # type: List[CorgiRecord]
    seen = {}  # type: Dict[str, str]
    for staged, path in paths:
        try:
            rows = read_table(staged)
        except (OSError, ValueError) as error:
            LOG.error("Cannot read CorgiSNPs summary %s (%s); skipped", path, error)
            continue
        require_columns(rows, (C_SAMPLE, C_QC, C_CLADE), path)
        has_amr = bool(rows) and C_AMR in rows[0]
        if rows and not has_amr:
            LOG.warning("%s has no %s column; FKS1 results unavailable for its samples", path, C_AMR)
        for row in rows:
            name = row[C_SAMPLE]
            if not name:
                continue
            if name in seen:
                LOG.warning("CorgiSNPs sample %r appears in %s and %s; keeping the first", name, seen[name], path)
                continue
            seen[name] = path
            base = linker.link(name)
            fks1 = parse_corgi_fks1(row.get(C_AMR, "")) if has_amr else None
            record = CorgiRecord(name, base, row[C_QC], row.get(C_QC_REASON, ""), row[C_CLADE], fks1, path)
            all_records.append(record)
            if base is None:
                LOG.debug("CorgiSNPs sample %r not in key", name)
            else:
                by_base[base].append(record)
    linked = sum(len(v) for v in by_base.values())
    LOG.info("CorgiSNPs: %d linked samples, %d not in key", linked, len(all_records) - linked)
    return by_base, all_records


def load_myco_summary(path: str, linker: SampleLinker) -> Dict[str, str]:
    rows = read_table(path)
    require_columns(rows, (M_SAMPLE, M_CLADE), path)
    clades = {}  # type: Dict[str, str]
    for row in rows:
        base = linker.link(row[M_SAMPLE])
        if base is None:
            continue
        if base in clades:
            LOG.warning("MycoSNP summary has %r more than once; keeping the first", base)
            continue
        clades[base] = row[M_CLADE]
    LOG.info("MycoSNP summary: %d linked samples", len(clades))
    return clades


def load_myco_fks1(path: str, linker: SampleLinker, keep_synonymous: bool) -> Dict[str, Set[str]]:
    rows = read_table(path)
    require_columns(rows, (F_SAMPLE, F_REGION, F_MUTATION), path)
    result = defaultdict(set)  # type: Dict[str, Set[str]]
    for row in rows:
        base = linker.link(row[F_SAMPLE])
        if base is None or myco_hotspot(row[F_REGION]) is None:
            continue
        mutation = normalize_protein_change(row[F_MUTATION])
        if not mutation or mutation == "p.":
            continue
        if not keep_synonymous and is_synonymous(mutation):
            LOG.debug("Dropping synonymous MycoSNP FKS1 change %s in %s", mutation, base)
            continue
        result[base].add(mutation)
    LOG.info("MycoSNP FKS1: hotspot mutations found in %d linked samples", len(result))
    return result
