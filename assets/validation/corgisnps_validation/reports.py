"""Accuracy/precision rows, summary metrics, missing-sample and QC reports, console output."""

import itertools
import re
from collections import OrderedDict, defaultdict
from typing import Dict, List, Optional, Set, Tuple

from .common import LOG, fmt_bool, fmt_set
from .evidence import CORGI_PREFIX, HC_PREFIX, MASK_PROBLEM_STATUSES
from .samples import CorgiRecord, Key, analyses_label, assigned, normalize_clade
from .snps import SNP_COUNT_KEYS, SnpComparison

MISSING_FIELDS = ["sample", "component", "analyses_affected", "missing_from", "detail"]
QC_FIELDS = ["corgisnps_sample", "key_sample", "key_components", "summary_file", "qc_status", "qc_reason",
             "handling"]
SNP_MISSING_SOURCES = {
    "missing_corgisnps_full_csv_column": "CorgiSNPs full.csv",
    "sample_not_in_mycosnp_vcfs": "MycoSNP VCF",
    "corgisnps_reference_not_in_mycosnp_sets": "MycoSNP VCF for the CorgiSNPs clade reference",
    "mycosnp_vcf_unavailable": "MycoSNP VCF (unusable)",
}


# ---------------------------------------------------------------------------
# Agreement helpers
# ---------------------------------------------------------------------------

def agree_vs_truth(test, truth) -> Optional[bool]:
    """Accuracy: no truth -> not evaluable; no test result but truth present -> disagreement."""
    if truth is None:
        return None
    if test is None:
        return False
    return test == truth


def agree_replicates(a, b) -> Optional[bool]:
    """Precision: both missing -> not evaluable; one missing -> disagreement."""
    if a is None and b is None:
        return None
    if a is None or b is None:
        return False
    return a == b


def set_breakdown(a: Optional[Set[str]], b: Optional[Set[str]]) -> Tuple[str, str, str]:
    if a is None or b is None:
        return "NA", "NA", "NA"
    return fmt_set(a & b), fmt_set(a - b), fmt_set(b - a)


def agreement_cell(analysis: str, analyses: Set[str], reason: str, compare) -> str:
    if analysis not in analyses:
        return "not_assigned"
    if reason:
        return "NA"
    return fmt_bool(compare())

# ---------------------------------------------------------------------------
# Accuracy replicate selection
# ---------------------------------------------------------------------------

def natural_key(name: str) -> Tuple:
    """Sort key where 'S-2' < 'S-10': digit runs compare as numbers, text case-insensitively."""
    parts = tuple((0, int(p), "") if p.isdigit() else (1, 0, p.lower()) for p in re.split(r"(\d+)", name) if p)
    return parts + ((2, 0, name),)


def select_accuracy_replicate(records: List[CorgiRecord], pass_values: Set[str], include_qc_fail: bool
                              ) -> CorgiRecord:
    """The one CorgiSNPs result used for a sample's accuracy comparison.

    A run includes every sequencing attempt, so QC is assessed first: replicates failing QC are
    failed attempts and are set aside, and the first remaining replicate by natural sort of the
    CorgiSNPs sample names is used. The choice among passing replicates depends only on their names,
    never on file order or results. If no replicate passes QC the sample has no successful attempt;
    the first replicate is returned so the row records it, and the sample is excluded from accuracy
    as corgisnps_qc_fail."""
    passing = records if include_qc_fail else [r for r in records if r.qc_passed(pass_values)]
    return min(passing or records, key=lambda r: natural_key(r.name))


# ---------------------------------------------------------------------------
# Result rows
# ---------------------------------------------------------------------------

def build_accuracy_rows(key, corgi, myco_clades, myco_fks1, fks1_available, pass_values, include_qc_fail):
    """One row per accuracy sample, comparing its selected CorgiSNPs replicate to MycoSNP."""
    rows = []
    for sample, components in key.items():
        if "accuracy" not in components:
            continue
        analyses = components["accuracy"]
        label = analyses_label(analyses)
        truth_present = sample in myco_clades or sample in myco_fks1
        truth_clade_raw = myco_clades.get(sample)
        truth_clade = normalize_clade(truth_clade_raw)
        truth_fks1 = (myco_fks1.get(sample, set()) if truth_present else None) if fks1_available else None
        records = corgi.get(sample, [])
        if not records:
            rows.append(OrderedDict([("sample", sample), ("analyses", label), ("corgisnps_sample", ""),
                                     ("evaluated", "FALSE"), ("exclusion_reason", "missing_corgisnps")]))
            continue
        rec = select_accuracy_replicate(records, pass_values, include_qc_fail)
        not_used = sorted((r.name for r in records if r is not rec), key=natural_key)
        failed_qc = [r for r in records if not r.qc_passed(pass_values)]
        if not include_qc_fail and len(failed_qc) == len(records):
            LOG.warning("Accuracy sample %s: none of its %d CorgiSNPs result(s) pass QC", sample, len(records))
        elif not_used:
            LOG.info("Accuracy sample %s: using replicate %s (not used: %s)", sample, rec.name, ", ".join(not_used))

        reason = ""
        if not truth_present:
            reason = "missing_mycosnp"
        elif not include_qc_fail and not rec.qc_passed(pass_values):
            reason = "corgisnps_qc_fail"
        row = OrderedDict()
        row["sample"] = sample
        row["analyses"] = label
        row["corgisnps_sample"] = rec.name
        row["corgisnps_replicates"] = len(records)
        row["corgisnps_replicates_not_used"] = ";".join(not_used)
        row["corgisnps_replicates_failed_qc"] = ";".join(sorted((r.name for r in failed_qc), key=natural_key))
        row["corgisnps_summary"] = rec.source
        row["corgisnps_qc_status"] = rec.qc_status
        row["corgisnps_qc_reason"] = rec.qc_reason
        row["evaluated"] = fmt_bool(not reason)
        row["exclusion_reason"] = reason
        row["clade_corgisnps"] = rec.clade or "NA"
        row["clade_mycosnp"] = truth_clade or "NA"
        row["clade_mycosnp_raw"] = truth_clade_raw or ""
        row["clade_agree"] = agreement_cell("clade", analyses, reason,
                                            lambda: agree_vs_truth(rec.clade, truth_clade))
        row["fks1_corgisnps"] = fmt_set(rec.fks1)
        row["fks1_mycosnp"] = fmt_set(truth_fks1)
        row["fks1_agree"] = agreement_cell("fks1", analyses, reason,
                                           lambda: agree_vs_truth(rec.fks1, truth_fks1))
        shared, corgi_only, myco_only = set_breakdown(rec.fks1, truth_fks1)
        row["fks1_shared"], row["fks1_corgisnps_only"], row["fks1_mycosnp_only"] = shared, corgi_only, myco_only
        rows.append(row)
    return rows


def build_precision_rows(key, corgi, pass_values, include_qc_fail):
    rows = []
    for sample, components in key.items():
        if "precision" not in components:
            continue
        analyses = components["precision"]
        label = analyses_label(analyses)
        records = sorted(corgi.get(sample, []), key=lambda r: natural_key(r.name))
        if len(records) < 2:
            LOG.warning("Precision sample %s has %d CorgiSNPs result(s); need >= 2", sample, len(records))
            rows.append(OrderedDict([("sample", sample), ("analyses", label),
                                     ("replicate_a", records[0].name if records else ""),
                                     ("replicate_b", ""), ("evaluated", "FALSE"),
                                     ("exclusion_reason", "fewer_than_2_replicates"),
                                     ("exclusion_detail", "found {} CorgiSNPs result(s){}".format(
                                         len(records), ": " + records[0].name if records else ""))]))
            continue
        for rec_a, rec_b in itertools.combinations(records, 2):
            reason = ""
            if not include_qc_fail and not (rec_a.qc_passed(pass_values) and rec_b.qc_passed(pass_values)):
                reason = "corgisnps_qc_fail"
            row = OrderedDict()
            row["sample"] = sample
            row["analyses"] = label
            row["replicate_a"] = rec_a.name
            row["replicate_b"] = rec_b.name
            row["qc_status_a"] = rec_a.qc_status
            row["qc_status_b"] = rec_b.qc_status
            row["qc_agree"] = fmt_bool(rec_a.qc_passed(pass_values) == rec_b.qc_passed(pass_values))
            row["evaluated"] = fmt_bool(not reason)
            row["exclusion_reason"] = reason
            row["clade_a"] = rec_a.clade or "NA"
            row["clade_b"] = rec_b.clade or "NA"
            row["clade_agree"] = agreement_cell("clade", analyses, reason,
                                                lambda: agree_replicates(rec_a.clade, rec_b.clade))
            row["fks1_a"] = fmt_set(rec_a.fks1)
            row["fks1_b"] = fmt_set(rec_b.fks1)
            row["fks1_agree"] = agreement_cell("fks1", analyses, reason,
                                               lambda: agree_replicates(rec_a.fks1, rec_b.fks1))
            shared, a_only, b_only = set_breakdown(rec_a.fks1, rec_b.fks1)
            row["fks1_shared"], row["fks1_a_only"], row["fks1_b_only"] = shared, a_only, b_only
            rows.append(row)
    return rows


def attach_snp_results(rows: List[Dict], comparisons: Dict[int, SnpComparison], names: Tuple[str, str],
                       threshold: int) -> None:
    """Add SNP columns to each row; rows without a comparison get NA/status.

    snp_agree is TRUE when total alt-allele differences < threshold."""
    a_name, b_name = names
    renamed = {"a_alt_only": "{}_alt_only".format(a_name), "b_alt_only": "{}_alt_only".format(b_name)}
    for i, row in enumerate(rows):
        comp = comparisons.get(i)
        if comp is None:
            row.setdefault("snp_status", "not_run" if row.get("evaluated") == "TRUE" else "NA")
            row["snp_agree"] = "not_assigned" if row["snp_status"] == "not_assigned" else "NA"
            continue
        row["snp_status"] = comp.status
        row["snp_agree"] = (fmt_bool(comp.counts["total_differences"] < threshold)
                            if comp.status == "ok" else "NA")
        row["snp_genome_positions"] = comp.genome_positions
        if comp.mask_status:
            row["snp_mycosnp_gvcf_mask"] = comp.mask_status
            row["snp_mycosnp_gvcf_mask_detail"] = comp.mask_detail
            row["snp_positions_masked_by_gvcf"] = comp.masked_positions if comp.status == "ok" else 0
            row["snp_corgisnps_alt_masked_by_gvcf"] = comp.masked_alt_b if comp.status == "ok" else 0
        for k in SNP_COUNT_KEYS:
            row["snp_" + renamed.get(k, k)] = comp.counts[k]

# ---------------------------------------------------------------------------
# Missing-sample and QC reports
# ---------------------------------------------------------------------------

def build_missing_report(key: Key, corgi: Dict[str, List[CorgiRecord]], acc_rows: List[Dict],
                         prec_rows: List[Dict], myco_clades: Dict[str, str], has_myco_summary: bool,
                         has_myco_fks1: bool, snps_run: bool, snps_missing_inputs: bool,
                         include_qc_fail: bool, pass_values: Set[str]) -> List[Dict]:
    """One row per (sample, component, missing input). Samples are excluded from the affected
    comparisons, never from the run."""
    out = []  # type: List[Dict]
    seen = set()

    def add(sample, component, analyses, source, detail):
        entry = (sample, component, source, detail)
        if entry in seen or not analyses:
            return
        seen.add(entry)
        out.append(OrderedDict(zip(MISSING_FIELDS, (sample, component, analyses_label(analyses), source, detail))))

    snps_expected = snps_run or snps_missing_inputs
    for component, rows in (("accuracy", acc_rows), ("precision", prec_rows)):
        by_sample = defaultdict(list)
        for row in rows:
            by_sample[row["sample"]].append(row)
        for sample, sample_rows in by_sample.items():
            analyses = key[sample][component]
            reasons = {r.get("exclusion_reason", "") for r in sample_rows}
            records = corgi.get(sample, [])

            if component == "accuracy":
                if "missing_corgisnps" in reasons:
                    add(sample, component, analyses, "CorgiSNPs summary", "no CorgiSNPs result found")
                    continue
                if "missing_mycosnp" in reasons:
                    add(sample, component, analyses, "MycoSNP results",
                        "not in the MycoSNP summary or FKS1 file" if has_myco_summary
                        else "MycoSNP summary not found")
                    continue
                if "clade" in analyses and sample not in myco_clades:
                    add(sample, component, {"clade"}, "MycoSNP summary",
                        "not in the MycoSNP summary" if has_myco_summary else "MycoSNP summary not found")
                if "fks1" in analyses and not has_myco_fks1:
                    add(sample, component, {"fks1"}, "MycoSNP FKS1 file", "MycoSNP FKS1 file not found")
            else:
                if "fewer_than_2_replicates" in reasons:
                    detail = next(r.get("exclusion_detail", "") for r in sample_rows)
                    add(sample, component, analyses, "CorgiSNPs summary", "need >= 2 CorgiSNPs results; " + detail)
                    continue

            if not include_qc_fail and component == "accuracy" and "corgisnps_qc_fail" in reasons:
                row = sample_rows[0]
                add(sample, component, analyses, "QC-passing CorgiSNPs result",
                    "none of {} CorgiSNPs result(s) pass QC (see qc_failures.csv)".format(
                        row["corgisnps_replicates"]))
                continue
            if not include_qc_fail and component == "precision":
                passing = [r for r in records if r.qc_passed(pass_values)]
                if len(passing) < 2:
                    add(sample, component, analyses, "QC-passing CorgiSNPs result(s)",
                        "{} of {} CorgiSNPs result(s) pass QC; need 2 (see qc_failures.csv)".format(
                            len(passing), len(records)))
                    continue

            if "snps" in analyses and snps_expected:
                for row in sample_rows:
                    status = row.get("snp_status", "")
                    if status in SNP_MISSING_SOURCES:
                        add(sample, component, {"snps"}, SNP_MISSING_SOURCES[status], row.get("snp_detail", ""))
                    elif not snps_run and row.get("evaluated") == "TRUE":
                        add(sample, component, {"snps"}, "CorgiSNPs full.csv", "no CorgiSNPs full.csv in the run")

    # gVCF masking / evidence inputs (only set when those features ran)
    for row in acc_rows:
        mask_problem = row.get("snp_mycosnp_gvcf_mask") in MASK_PROBLEM_STATUSES
        if mask_problem:
            out.append(OrderedDict(zip(MISSING_FIELDS, (
                row["sample"], "accuracy", "snps", "MycoSNP HaplotypeCaller gVCF",
                "{}: {}".format(row["snp_mycosnp_gvcf_mask"], row.get("snp_mycosnp_gvcf_mask_detail", ""))))))
        for column, source in (("snp_mycosnp_gvcf", "MycoSNP HaplotypeCaller gVCF"),
                               ("snp_corgisnps_vcf", "CorgiSNPs VCF")):
            if row.get(column) == "not_found" and not (mask_problem and column == "snp_mycosnp_gvcf"):
                out.append(OrderedDict(zip(MISSING_FIELDS, (
                    row["sample"], "accuracy", "snps", source,
                    "{} SNP difference(s) have no {} evidence".format(row.get("snp_total_differences", ""),
                                                                    source)))))
    return out


def build_qc_report(all_records: List[CorgiRecord], key, pass_values: Set[str], include_qc_fail: bool
                    ) -> List[Dict]:
    """Every CorgiSNPs sample (in the key or not) whose qc_status is not a passing value."""
    out = []
    for rec in sorted(all_records, key=lambda r: (r.source, r.name)):
        if rec.qc_passed(pass_values):
            continue
        components = sorted(key.get(rec.base, {})) if rec.base else []
        if not components:
            handling = "not in key"
        elif include_qc_fail:
            handling = "included (--include-qc-fail)"
        else:
            handling = "excluded from comparisons"
        out.append(OrderedDict(zip(QC_FIELDS, (
            rec.name, rec.base or "", ";".join(components), rec.source, rec.qc_status, rec.qc_reason, handling)))
        )
    return out


# ---------------------------------------------------------------------------
# Summary metrics
# ---------------------------------------------------------------------------

def metric_row(component, metric, agreements, comparisons, n_samples=0, not_evaluated=0, note=""):
    pct = "{:.4f}".format(100.0 * agreements / comparisons) if comparisons else "NA"
    return OrderedDict([("component", component), ("metric", metric), ("agreements", agreements),
                        ("comparisons", comparisons), ("percent_agreement", pct), ("samples", n_samples),
                        ("not_evaluable", not_evaluated), ("note", note)])


def boolean_metric(component, metric, rows, column, analysis=None, note=""):
    """agreements/comparisons over rows assigned to `analysis` (all rows if None)."""
    if analysis is not None:
        rows = [r for r in rows if assigned(r, analysis)]
    evaluated = [r for r in rows if r.get("evaluated") == "TRUE"]
    compared = [r for r in evaluated if r.get(column) in ("TRUE", "FALSE")]
    agree = sum(r[column] == "TRUE" for r in compared)
    return metric_row(component, metric, agree, len(compared), len({r["sample"] for r in compared}),
                      len(evaluated) - len(compared), note)


def _snp_metric_rows(component, rows, suffix, threshold):
    ok = [r for r in rows if r.get("snp_status") == "ok"]
    compared = sum(r["snp_positions_compared"] for r in ok)
    diffs = sum(r["snp_total_differences"] for r in ok)
    alt_sites = sum(r["snp_alt_sites_compared"] for r in ok)
    concordant_alt = sum(r["snp_concordant_alt"] for r in ok)
    agree = sum(r.get("snp_agree") == "TRUE" for r in ok)
    n_samples = len({r["sample"] for r in ok})
    not_run = sum(1 for r in rows if r.get("evaluated") == "TRUE" and r.get("snp_status") != "ok")
    unit = "samples" if component == "accuracy" else "pairs"
    return [
        metric_row(component, "snps" + suffix, agree, len(ok), n_samples, not_run,
                   "{} with < {} total alt-allele differences".format(unit, threshold)),
        metric_row(component, "snp_positions" + suffix, compared - diffs, compared, n_samples, not_run,
                   "pooled genome positions; agreement = compared - differences"),
        metric_row(component, "snp_alt_sites" + suffix, concordant_alt, alt_sites, n_samples, not_run,
                   "positions where either call is alt (both non-N)"),
    ]


def snp_metrics(component, rows, threshold):
    """Pooled across clades, then one block per clade reference when there is more than one."""
    rows = [r for r in rows if assigned(r, "snps")]
    out = _snp_metric_rows(component, rows, "", threshold)
    references = sorted({r["snp_reference"] for r in rows if r.get("snp_status") == "ok"})
    if len(references) > 1:
        for reference in references:
            out.extend(_snp_metric_rows(component, [r for r in rows if r.get("snp_reference") == reference],
                                        " [{}]".format(reference), threshold))
    return out


def build_summary(acc_rows: List[Dict], prec_rows: List[Dict], snps_run: bool, threshold: int) -> List[Dict]:
    summary = []
    if acc_rows:
        summary.append(boolean_metric("accuracy", "clade", acc_rows, "clade_agree", "clade"))
        summary.append(boolean_metric("accuracy", "fks1_hotspot", acc_rows, "fks1_agree", "fks1",
                                      "per-sample identical hotspot mutation set"))
        if snps_run:
            summary.extend(snp_metrics("accuracy", acc_rows, threshold))
        evaluated = sum(r.get("evaluated") == "TRUE" for r in acc_rows)
        summary.append(metric_row("accuracy", "samples_evaluated", evaluated, len(acc_rows),
                                  len({r["sample"] for r in acc_rows}), note="rows excluded: missing results or QC fail"))
    if prec_rows:
        summary.append(boolean_metric("precision", "qc_status", [dict(r, evaluated="TRUE") for r in prec_rows
                                                                 if "qc_agree" in r], "qc_agree", None,
                                      "replicate pairs with the same QC outcome (all precision pairs)"))
        summary.append(boolean_metric("precision", "clade", prec_rows, "clade_agree", "clade"))
        summary.append(boolean_metric("precision", "fks1_hotspot", prec_rows, "fks1_agree", "fks1",
                                      "per-pair identical hotspot mutation set"))
        if snps_run:
            summary.extend(snp_metrics("precision", prec_rows, threshold))
    return summary


# ---------------------------------------------------------------------------
# Console output
# ---------------------------------------------------------------------------

def print_metrics(summary: List[Dict]) -> None:
    width = max([len(r["component"] + r["metric"]) for r in summary] + [10]) + 3
    line = "{:<{w}} {:>12} {:>12} {:>10} {:>8}"
    print("\n" + line.format("metric", "agreements", "comparisons", "%", "samples", w=width))
    for r in summary:
        print(line.format("{}:{}".format(r["component"], r["metric"]), r["agreements"], r["comparisons"],
                          r["percent_agreement"], r["samples"], w=width))


def print_missing(rows: List[Dict], path: str) -> None:
    print_report("Missing samples: {} sample(s), {} issue(s)".format(
                     len({(r["sample"], r["component"]) for r in rows}), len(rows)),
                 rows, path,
                 lambda r: "{} [{}: {}] missing from {} - {}".format(
                     r["sample"], r["component"], r["analyses_affected"], r["missing_from"], r["detail"]))


def print_qc_failures(rows: List[Dict], path: str) -> None:
    print_report("CorgiSNPs samples failing QC: {}".format(len(rows)), rows, path,
                 lambda r: "{} ({}{}) - {}{}".format(
                     r["corgisnps_sample"], r["qc_status"] or "no status",
                     ": " + r["qc_reason"] if r["qc_reason"] else "", r["handling"],
                     " [{}: {}]".format(r["key_sample"], r["key_components"]) if r["key_sample"] else ""))


def print_evidence_summary(rows: List[Dict], per_sample: List[Dict], path: str, summary_path: str) -> None:
    print("\nSNP disagreements with pipeline evidence: {} site(s) in {} sample(s) -> {}".format(
        len(rows), len(per_sample), path))
    for prefix, label in ((HC_PREFIX, "MycoSNP HaplotypeCaller gVCF"), (CORGI_PREFIX, "CorgiSNPs VCF")):
        column = prefix + "assessment"
        if not rows or column not in rows[0]:
            continue
        tally = defaultdict(int)  # type: Dict[str, int]
        for row in rows:
            tally[row[column] if row[prefix + "status"] in ("record", "no_record") else row[prefix + "status"]] += 1
        print("  {}: {}".format(label, ", ".join("{} {}".format(v, k) for k, v in
                                                 sorted(tally.items(), key=lambda kv: -kv[1]))))
    print("  per-sample counts -> {}".format(summary_path))


def print_report(title: str, rows: List[Dict], path: str, line, limit: int = 50) -> None:
    print("\n{} -> {}".format(title, path))
    if not rows:
        print("  none")
    for row in rows[:limit]:
        print("  " + line(row))
    if len(rows) > limit:
        print("  ... {} more".format(len(rows) - limit))
