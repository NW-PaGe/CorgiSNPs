"""Locate the inputs in a CorgiSNPs output directory and the MycoSNP truth dataset, local or on S3.

For an S3 location only the files the validation reads are downloaded (`aws s3 sync` with include
patterns), into a local mirror; sync skips files that are already up to date, so repeated runs
download nothing new. Local locations are read in place.

Truth dataset layout
--------------------
    validation_key.csv
    myco_variants.csv                    optional; clade -> reference file name (else the copy next
                                         to validate_corgisnps.py)
    clade-specific/<clade-dir>/<reference>.fna[.gz]
    clade-specific/<clade-dir>/results/combined/finalfiltered/finalfiltered.vcf.gz
    clade-specific/<clade-dir>/results/samples/<sample>/variant_calling/haplotypecaller/<sample>.g.vcf.gz
    fks1/.../*_fks1.csv                  e.g. results/snpeff/combined_cauris_refB11205_fks1.csv
    pre-mycosnp/.../pre-mycosnp-summary.csv

A clade's directory is the one holding its reference. Its converted MycoSNP CSV is built once into
that directory (mycosnp_full.csv, with a .build.json record) and gVCF masks go to
<truth>/validation_cache, so every later validation against the same truth dataset reuses them.

CorgiSNPs output directory (one run)
-----------------------------------
    *CorgiSNPs-summary.csv, *_full.csv.gz (or *_full.csv) and the per-sample tagged VCFs, anywhere below.
"""

import fnmatch
import glob
import os
import re
import shlex
import subprocess
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from .common import LOG, read_table, require_columns

TRUTH_KEY = "validation_key.csv"
TRUTH_REFERENCES = "myco_variants.csv"
TRUTH_PRE_MYCOSNP = "pre-mycosnp/*pre-mycosnp-summary.csv"
TRUTH_FKS1 = "fks1/*_fks1.csv"
CLADE_VCF = "*combined/finalfiltered/*.vcf.gz"
CLADE_GVCF = "*haplotypecaller/*.g.vcf.gz"
CLADE_BUILD = "mycosnp_full.csv"
CORGI_SUMMARY = "*CorgiSNPs-summary.csv"
CORGI_FULL = ("*_full.csv.gz", "*_full.csv")


def is_s3(path: str) -> bool:
    return path.startswith("s3://")


def slug(path: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", re.sub(r"^s3://", "", path.rstrip("/"))).strip("_")


def mirror_path(work_dir: str, kind: str, location: str) -> str:
    """Where an S3 location is downloaded: <work_dir>/<kind>/<bucket_prefix>."""
    return os.path.join(work_dir, kind, slug(location))


class Source:
    """A directory tree that is either local or an S3 prefix mirrored to `mirror`."""

    def __init__(self, root: str, mirror: Optional[str] = None):
        self.root = root.rstrip("/")
        self.local = mirror if is_s3(root) else self.root
        if self.local is None:
            raise ValueError("an S3 source needs a local mirror directory")
        if not is_s3(root) and not os.path.isdir(self.local):
            raise SystemExit("Not a directory: {}".format(root))

    def fetch(self, patterns: Sequence[str]) -> None:
        """Download the files matching `patterns` (relative to the root) unless already current."""
        if not is_s3(self.root):
            return
        os.makedirs(self.local, exist_ok=True)
        cmd = ["aws", "s3", "sync", self.root + "/", self.local + "/", "--no-progress", "--exclude", "*"]
        for pattern in patterns:
            cmd += ["--include", pattern]
        LOG.info("Running: %s", " ".join(shlex.quote(c) for c in cmd))
        subprocess.run(cmd, check=True)

    def find(self, pattern: str) -> List[str]:
        """Local paths whose path relative to the root matches `pattern` ('*' also matches '/')."""
        found = []
        for directory, _, names in os.walk(self.local):
            for name in names:
                path = os.path.join(directory, name)
                if fnmatch.fnmatch(os.path.relpath(path, self.local).replace(os.sep, "/"), pattern):
                    found.append(path)
        return sorted(found)

    def find_one(self, pattern: str, what: str, prefer_name: Optional[str] = None) -> str:
        hits = self.find(pattern)
        if prefer_name and len(hits) > 1:
            hits = [h for h in hits if os.path.basename(h) == prefer_name] or hits
        if len(hits) != 1:
            raise SystemExit("Expected one {} ({}) under {}, found {}{}".format(
                what, pattern, self.root, len(hits), ": " + ", ".join(hits) if hits else ""))
        return hits[0]


# ---------------------------------------------------------------------------
# Truth dataset
# ---------------------------------------------------------------------------

@dataclass
class TruthInputs:
    root: str  # local truth directory (the mirror for S3)
    key: str
    myco_summary: str
    myco_fks1: str
    clades: List[Tuple[str, str, str, Optional[str]]]  # clade, VCF, reference, build path
    gvcf_dirs: List[str] = field(default_factory=list)

    @property
    def cache_dir(self) -> str:
        return os.path.join(self.root, "validation_cache")


def read_reference_names(path: str) -> List[Tuple[str, str]]:
    """(clade, reference file name) from a clade,vcf,reference CSV; only the reference's file name is used."""
    rows = read_table(path)
    require_columns(rows, ("clade", "reference"), path)
    return [(r["clade"], os.path.basename(r["reference"])) for r in rows if r["clade"]]


def resolve_truth(root: str, mirror: str, default_references: str) -> TruthInputs:
    source = Source(root, mirror)
    source.fetch([TRUTH_KEY, TRUTH_REFERENCES])
    in_truth = os.path.join(source.local, TRUTH_REFERENCES)
    references = in_truth if os.path.isfile(in_truth) else default_references
    clade_refs = read_reference_names(references)
    LOG.info("Clade references from %s: %s", references, ", ".join("{}={}".format(c, r) for c, r in clade_refs))

    ref_patterns = []
    for _, ref_name in clade_refs:
        ref_patterns += ["clade-specific/*/" + ref_name, "clade-specific/*/" + ref_name + ".gz"]
    source.fetch(ref_patterns + ["clade-specific/" + CLADE_VCF, "clade-specific/" + CLADE_GVCF,
                                 TRUTH_FKS1, TRUTH_PRE_MYCOSNP])

    clades, gvcf_dirs = [], []
    for clade, ref_name in clade_refs:
        refs = source.find("clade-specific/*/" + glob.escape(ref_name)) + \
            source.find("clade-specific/*/" + glob.escape(ref_name) + ".gz")
        if len(refs) != 1:
            raise SystemExit("Expected one {} reference {} under {}/clade-specific, found {}{}".format(
                clade, ref_name, source.root, len(refs), ": " + ", ".join(refs) if refs else ""))
        clade_dir = os.path.dirname(refs[0])
        clade_rel = os.path.relpath(clade_dir, source.local).replace(os.sep, "/")
        vcf = source.find_one(glob.escape(clade_rel) + "/" + CLADE_VCF, clade + " finalfiltered VCF",
                              prefer_name="finalfiltered.vcf.gz")
        n_gvcfs = len(source.find(glob.escape(clade_rel) + "/" + CLADE_GVCF))
        LOG.info("%s: %s (reference %s, %d gVCFs)", clade, clade_rel, os.path.basename(refs[0]), n_gvcfs)
        clades.append((clade, vcf, refs[0], os.path.join(clade_dir, CLADE_BUILD)))
        gvcf_dirs.append(clade_dir)

    return TruthInputs(
        root=source.local,
        key=source.find_one(TRUTH_KEY, "validation key"),
        myco_summary=source.find_one(TRUTH_PRE_MYCOSNP, "pre-MycoSNP summary"),
        myco_fks1=source.find_one(TRUTH_FKS1, "FKS1 variant table"),
        clades=clades, gvcf_dirs=gvcf_dirs)


# ---------------------------------------------------------------------------
# CorgiSNPs output directory
# ---------------------------------------------------------------------------

@dataclass
class CorgiInputs:
    summaries: List[str] = field(default_factory=list)
    full_csvs: List[str] = field(default_factory=list)
    vcfs: List[str] = field(default_factory=list)


def resolve_corgi(root: str, mirror: str, vcf_patterns: Sequence[str]) -> CorgiInputs:
    """Find (downloading from S3 into `mirror` if needed) the inputs in one CorgiSNPs output directory."""
    inputs = CorgiInputs()
    source = Source(root, mirror)
    source.fetch([CORGI_SUMMARY, *CORGI_FULL, *vcf_patterns])
    summaries = source.find(CORGI_SUMMARY)
    if not summaries:
        raise SystemExit("No {} under {}".format(CORGI_SUMMARY, root))
    if len(summaries) > 1:
        LOG.warning("%d CorgiSNPs summaries under %s; using all: %s", len(summaries), root, ", ".join(summaries))
    full = {}  # one file per table: plain if both plain and gzipped exist
    for pattern in reversed(CORGI_FULL):
        for path in source.find(pattern):
            full.setdefault(path[:-3] if path.endswith(".gz") else path, path)
    if not full:
        LOG.warning("No CorgiSNPs full.csv files under %s; SNP comparisons will not run", root)
    vcfs = sorted({p for pattern in vcf_patterns for p in source.find(pattern)})
    LOG.info("CorgiSNPs %s: %d summary, %d full.csv, %d VCF file(s)", root, len(summaries), len(full), len(vcfs))
    inputs.summaries = summaries
    inputs.full_csvs = sorted(full.values())
    inputs.vcfs = vcfs
    return inputs
