"""gVCF masks for SNP comparisons and the SNP disagreement evidence report."""

import os
from collections import OrderedDict, defaultdict
from typing import Dict, List, Optional, Set, Tuple

from . import vcf as vcf_evidence
from .cache import Cache, cache_key, file_stamp
from .common import LOG
from .snps import Masker, SnpComparison

EVIDENCE_SITE_FIELDS = ["sample", "mycosnp_sample", "corgisnps_sample", "snp_reference", "chrom", "pos",
                        "ref", "mycosnp_call", "corgisnps_call", "difference_type", "mycosnp_filter",
                        "corgisnps_filter"]
EVIDENCE_SUMMARY_FIELDS = ["sample", "mycosnp_sample", "corgisnps_sample", "snp_reference", "differences"]
HC_PREFIX, CORGI_PREFIX = "mycosnp_gvcf_", "corgisnps_vcf_"
DIFFERENCE_TYPES = ("mycosnp_alt_only", "corgisnps_alt_only", "different_alt_alleles")
ACCURACY_DIFFERENCE_NAMES = {"a_alt_only": "mycosnp_alt_only", "b_alt_only": "corgisnps_alt_only"}
MASK_PROBLEM_STATUSES = ("no_gvcf", "gvcf_unreadable", "gvcf_wrong_reference")


def index_vcfs(roots: List[str], patterns: List[str], label: str, linker=None
               ) -> Optional[vcf_evidence.VcfIndex]:
    if not roots:
        return None
    return vcf_evidence.VcfIndex(vcf_evidence.find_files(roots, patterns), label, linker)


# ---------------------------------------------------------------------------
# gVCF masks
# ---------------------------------------------------------------------------

def load_mask(vcf: vcf_evidence.SampleVcf, names: List[str], cache: Cache, min_depth: int, min_gq: int,
              block_depth: str) -> vcf_evidence.CallableMask:
    """Callability mask for one gVCF, read from the cache when the gVCF and settings are unchanged."""
    column = vcf.column_for(names)
    key = cache_key("gvcf_mask", file_stamp(vcf.path), column, min_depth, min_gq, block_depth,
                    file_stamp(vcf_evidence.__file__))
    path = cache.path("gvcf_mask", vcf.stem, key, ".json")
    if os.path.isfile(path):
        LOG.info("Reusing cached gVCF mask %s", path)
        return vcf_evidence.CallableMask.from_json(vcf.path, cache.read_json(path), min_depth, min_gq, block_depth)
    mask = vcf_evidence.CallableMask.from_vcf(vcf, names, min_depth, min_gq, block_depth)
    cache.write_json(path, mask.to_json())
    return mask


def make_masker(gvcfs: vcf_evidence.VcfIndex, acc_rows: List[Dict], cache: Cache, min_depth: int, min_gq: int,
                block_depth: str) -> Masker:
    """Return a callback giving each accuracy comparison a mask from its MycoSNP sample's gVCF."""

    def masker(comps: List[SnpComparison], row_indexes: List[int], contigs: Set[str]) -> None:
        for comp, i in zip(comps, row_indexes):
            sample = acc_rows[i]["sample"]
            vcf, note = gvcfs.find([comp.col_a, sample], sample, contigs)
            if vcf is None:
                comp.mask_status, comp.mask_detail = "no_gvcf", "no gVCF found; MycoSNP calls not masked"
                LOG.warning("No MycoSNP gVCF for %s; its SNP comparison is not masked", sample)
                continue
            try:
                mask = load_mask(vcf, [comp.col_a, sample], cache, min_depth, min_gq, block_depth)
            except (OSError, ValueError, EOFError, IndexError, KeyError) as error:
                comp.mask_status, comp.mask_detail = "gvcf_unreadable", "{}: {}".format(vcf.path, error)
                LOG.error("Cannot read MycoSNP gVCF %s (%s); %s not masked", vcf.path, error, sample)
                continue
            if contigs and not mask.contigs() & contigs:
                comp.mask_status = "gvcf_wrong_reference"
                comp.mask_detail = "{} has no contigs of the comparison reference; not masked".format(vcf.path)
                LOG.warning("%s: %s", sample, comp.mask_detail)
                continue
            comp.mask = mask.cursor()
            comp.mask_status = "applied"
            comp.mask_detail = "{} ({}){}".format(vcf.path, mask.describe(), "; " + note if note else "")
            LOG.info("%s: gVCF mask from %s (%s)", sample, vcf.path, mask.describe())

    return masker


# ---------------------------------------------------------------------------
# Disagreement evidence
# ---------------------------------------------------------------------------

def _sample_evidence(index: Optional[vcf_evidence.VcfIndex], names: List[str], base: Optional[str],
                     targets: Dict[str, List[int]], label: str):
    """Return (vcf path or '', note, {(chrom, pos): [records]} or None, failure evidence or None)."""
    if index is None:
        return "", "", None, None
    vcf, note = index.find(names, base, set(targets))
    if vcf is None:
        return "", "", None, vcf_evidence.unavailable("no_vcf", "no {} found".format(label))
    if vcf.contigs and not any(c in vcf.contigs for c in targets):
        reason = "{} is on a different reference (contigs {})".format(
            label, ", ".join(sorted(vcf.contigs)[:3]) + (", ..." if len(vcf.contigs) > 3 else ""))
        return vcf.path, note, None, vcf_evidence.unavailable("wrong_reference", reason)
    try:
        LOG.info("Reading %s %s for %d site(s)", label, vcf.path, sum(len(v) for v in targets.values()))
        return vcf.path, note, vcf_evidence.collect_records(vcf, names, targets), None
    except (OSError, ValueError, EOFError, IndexError) as error:
        LOG.error("Cannot read %s %s (%s)", label, vcf.path, error)
        return vcf.path, note, None, vcf_evidence.unavailable("unreadable", "unreadable: {}".format(error))


def build_disagreement_evidence(acc_rows: List[Dict], acc_comps: Dict[int, SnpComparison],
                                gvcfs: Optional[vcf_evidence.VcfIndex],
                                corgi_vcfs: Optional[vcf_evidence.VcfIndex], min_gq: int
                                ) -> Tuple[List[Dict], List[Dict]]:
    """One evidence row per accuracy SNP difference, plus one summary row per sample."""
    evidence_rows, summary_rows = [], []  # type: List[Dict], List[Dict]
    for i in sorted(acc_comps):
        comp, row = acc_comps[i], acc_rows[i]
        if comp.status != "ok":
            continue
        if gvcfs is not None:
            row["snp_mycosnp_gvcf"] = ""
        if not comp.differences:
            continue
        sample = row["sample"]
        targets = defaultdict(list)  # type: Dict[str, List[int]]
        for chrom, pos, *_ in comp.differences:
            targets[chrom].append(pos)

        hc_path, hc_note, hc_records, hc_fail = _sample_evidence(
            gvcfs, [comp.col_a, sample], sample, targets, "HaplotypeCaller gVCF")
        cg_path, cg_note, cg_records, cg_fail = _sample_evidence(
            corgi_vcfs, [comp.col_b], None, targets, "CorgiSNPs VCF")
        if gvcfs is not None:
            row["snp_mycosnp_gvcf"] = hc_path or "not_found"
        if corgi_vcfs is not None:
            row["snp_corgisnps_vcf"] = cg_path or "not_found"

        summary = OrderedDict([
            ("sample", sample), ("mycosnp_sample", comp.col_a), ("corgisnps_sample", comp.col_b),
            ("snp_reference", row.get("snp_reference", "")), ("differences", len(comp.differences))])
        for kind in DIFFERENCE_TYPES:
            summary[kind] = 0
        if gvcfs is not None:
            summary["mycosnp_gvcf"] = hc_path or "not_found"
        if corgi_vcfs is not None:
            summary["corgisnps_vcf"] = cg_path or "not_found"
        summary["notes"] = "; ".join(n for n in (hc_note, cg_note) if n)
        hc_tally, cg_tally = defaultdict(int), defaultdict(int)  # type: Dict[str, int], Dict[str, int]

        for chrom, pos, ref, myco_call, corgi_call, kind, filter_a, filter_b in sorted(comp.differences):
            kind = ACCURACY_DIFFERENCE_NAMES.get(kind, kind)  # file A is MycoSNP, file B CorgiSNPs
            out = OrderedDict(zip(EVIDENCE_SITE_FIELDS, (
                sample, comp.col_a, comp.col_b, row.get("snp_reference", ""), chrom, pos, ref, myco_call,
                corgi_call, kind, filter_a, filter_b)))
            summary[kind] += 1
            phrases = []
            for index, records, failure, prefix, label, absent_means_ref, tally in (
                    (gvcfs, hc_records, hc_fail, HC_PREFIX, "MycoSNP HC", False, hc_tally),
                    (corgi_vcfs, cg_records, cg_fail, CORGI_PREFIX, "CorgiSNPs", True, cg_tally)):
                if index is None:
                    continue
                if failure is not None:
                    ev = failure
                else:
                    ev = vcf_evidence.evidence_for(records.get((chrom, pos), []), pos, ref, myco_call,
                                                   corgi_call, min_gq, absent_means_ref)
                for k, v in ev.items():
                    out[prefix + k] = v
                tally[ev["assessment"] if failure is None else ev["status"]] += 1
                phrases.append(vcf_evidence.describe_evidence(label, ev))
            out["evidence_summary"] = " | ".join(phrases)
            evidence_rows.append(out)

        for prefix, tally in ((HC_PREFIX, hc_tally), (CORGI_PREFIX, cg_tally)):
            for k, v in sorted(tally.items()):
                summary[prefix + k] = v
        summary_rows.append(summary)
    fill_zero(summary_rows, (HC_PREFIX, CORGI_PREFIX))
    return evidence_rows, summary_rows


def fill_zero(rows: List[Dict], prefixes: Tuple[str, ...]) -> None:
    """Give every summary row the same assessment columns (0 when absent)."""
    keys = sorted({k for r in rows for k in r if k.startswith(prefixes)},
                  key=lambda k: (prefixes.index(next(p for p in prefixes if k.startswith(p))), k))
    for i, row in enumerate(rows):
        ordered = OrderedDict((k, v) for k, v in row.items() if not k.startswith(prefixes))
        for k in keys:
            ordered[k] = row.get(k, 0)
        rows[i] = ordered
