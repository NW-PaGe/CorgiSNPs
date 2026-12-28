"""The SNP disagreement evidence report."""

from collections import OrderedDict, defaultdict
from typing import Dict, List, Optional, Tuple

from . import vcf as vcf_evidence
from .common import LOG
from .snps import SnpComparison

EVIDENCE_SITE_FIELDS = ["sample", "mycosnp_sample", "corgisnps_sample", "snp_reference", "chrom", "pos",
                        "ref", "mycosnp_call", "corgisnps_call", "difference_type", "mycosnp_filter",
                        "corgisnps_filter"]
EVIDENCE_SUMMARY_FIELDS = ["sample", "mycosnp_sample", "corgisnps_sample", "snp_reference", "differences"]
HC_PREFIX, CORGI_PREFIX = "mycosnp_gvcf_", "corgisnps_vcf_"
DIFFERENCE_TYPES = ("mycosnp_alt_only", "corgisnps_alt_only", "different_alt_alleles")
ACCURACY_DIFFERENCE_NAMES = {"a_alt_only": "mycosnp_alt_only", "b_alt_only": "corgisnps_alt_only"}
MASK_PROBLEM_STATUSES = ("no_gvcf", "gvcf_unreadable", "gvcf_wrong_reference")


# ---------------------------------------------------------------------------
# Disagreement evidence
# ---------------------------------------------------------------------------

def _sample_evidence(index: Optional[vcf_evidence.VcfIndex], names: List[str], base: Optional[str],
                     targets: Dict[str, List[int]], label: str):
    """Return (vcf location or '', note, {(chrom, pos): [records]} or None, failure evidence or None)."""
    if index is None:
        return "", "", None, None
    vcf, note = index.find(names, base, set(targets))
    if vcf is None:
        return "", "", None, vcf_evidence.unavailable("no_vcf", "no {} found".format(label))
    if vcf.contigs and not any(c in vcf.contigs for c in targets):
        reason = "{} is on a different reference (contigs {})".format(
            label, ", ".join(sorted(vcf.contigs)[:3]) + (", ..." if len(vcf.contigs) > 3 else ""))
        return vcf.location, note, None, vcf_evidence.unavailable("wrong_reference", reason)
    try:
        LOG.info("Reading %s %s for %d site(s)", label, vcf.location, sum(len(v) for v in targets.values()))
        return vcf.location, note, vcf_evidence.collect_records(vcf, names, targets), None
    except (OSError, ValueError, EOFError, IndexError) as error:
        LOG.error("Cannot read %s %s (%s)", label, vcf.location, error)
        return vcf.location, note, None, vcf_evidence.unavailable("unreadable", "unreadable: {}".format(error))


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
