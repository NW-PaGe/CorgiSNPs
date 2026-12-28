"""The command each Nextflow process runs (see validation_steps.py) and the files passed between them.

plan      reads every input's header and decides what is compared with what -> plan.json
convert   one clade's MycoSNP VCF -> mycosnp_full.csv, convert.json
mask      one MycoSNP gVCF -> mask.json
compare   one group from plan.json -> <group>.result.json, <group>.differences.csv
evidence  one accuracy group's differences -> <group>.evidence.json
report    everything above -> the CSV reports

Nextflow stages each list of files as <directory>/1/<name>, <directory>/2/<name>, ... in the order of
the location lists written by main.nf, so names may repeat and reports show the original locations.
"""

import csv
import json
import os
import signal
import subprocess
import sys
import tempfile
from typing import Dict, List, Optional, Tuple

from . import evidence, reports, vcf
from .common import LOG, load_module, open_text, write_rows
from .samples import SampleLinker, key_wants, load_corgi_summaries, load_myco_fks1, load_myco_summary, read_key
from .snps import (COMPARER_NAME, CONVERTER_NAME, DETAIL_FIELDS, SnpComparison, SnpEngine, WideCsv,
                   assign_references, convert_myco_vcf, load_clade_sets, plan_snp_comparisons)

SNPDISTS_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))),
                            "mycosnp_corgisnps_snpdists")
GVCF_LABEL, CORGI_VCF_LABEL = "MycoSNP HaplotypeCaller gVCF", "CorgiSNPs VCF"
RESULT_FIELDS = ("status", "counts", "genome_positions", "mask_status", "mask_detail", "masked_positions",
                 "masked_alt_b", "differences")


def read_json(path: str):
    with open(path) as handle:
        return json.load(handle)


def write_json(path: str, data) -> None:
    with open(path, "w") as handle:
        json.dump(data, handle, separators=(",", ":"))


def staged(directory: str, locations: Optional[List[str]] = None) -> List[Tuple[str, str]]:
    """(staged path, original location) of the files in <directory>/<n>/, in order of n."""
    paths = []
    if os.path.isdir(directory):
        for number in sorted(os.listdir(directory), key=int):
            folder = os.path.join(directory, number)
            paths += [os.path.join(folder, name) for name in os.listdir(folder)]
    if locations is None:
        return [(p, p) for p in paths]
    if len(paths) != len(locations):
        raise SystemExit("{} has {} files, expected {}".format(directory, len(paths), len(locations)))
    return list(zip(paths, locations))


class Inputs:
    """The sample key and the summary tables, read by both plan and report."""

    def __init__(self, args, locations: Dict[str, List[str]]):
        self.key = read_key(args.key)
        self.linker = SampleLinker(self.key.keys(), args.sample_regex)
        self.pass_values = {v.strip().upper() for v in args.qc_pass_values.split(",") if v.strip()}
        self.corgi, self.all_corgi_records = load_corgi_summaries(
            staged("summaries", locations["summaries"]), self.linker)
        self.myco_clades = load_myco_summary(args.myco_summary, self.linker)
        self.myco_fks1 = load_myco_fks1(args.myco_fks1, self.linker, args.keep_synonymous)


# ---------------------------------------------------------------------------
# plan
# ---------------------------------------------------------------------------

def plan(args) -> None:
    locations = read_json(args.locations)
    data = Inputs(args, locations)
    acc_rows = reports.build_accuracy_rows(data.key, data.corgi, data.myco_clades, data.myco_fks1, True,
                                           data.pass_values, args.include_qc_fail)
    prec_rows = reports.build_precision_rows(data.key, data.corgi, data.pass_values, args.include_qc_fail)

    full_csvs = staged("full_csvs", locations["full_csvs"])
    requested = not args.skip_snps and any(key_wants(data.key, c, "snps") for c in ("accuracy", "precision"))
    if requested and not full_csvs:
        LOG.warning("No CorgiSNPs full.csv files in the run; skipping SNP comparisons")
    groups = []  # type: List[Dict]
    if requested and full_csvs:
        groups = plan_groups(args, locations, data, acc_rows, prec_rows, full_csvs)
    write_json("plan.json", {
        "accuracy": acc_rows, "precision": prec_rows, "groups": groups,
        "snps_run": requested and bool(full_csvs), "snps_missing_inputs": requested and not full_csvs,
        "evidence": requested and bool(full_csvs) and key_wants(data.key, "accuracy", "snps")})


def plan_groups(args, locations, data: Inputs, acc_rows, prec_rows, full_csvs) -> List[Dict]:
    clade_vcfs, clade_refs = staged("clade_vcfs"), staged("clade_references")
    clade_sets = load_clade_sets([(clade, vcf_path, reference) for clade, (vcf_path, _), (reference, _)
                                  in zip(locations["clades"], clade_vcfs, clade_refs)])
    wides = []  # type: List[WideCsv]
    for index, (path, location) in enumerate(full_csvs):
        try:
            wides.append(WideCsv(path, location, index))
        except (OSError, ValueError, EOFError) as error:
            LOG.error("Cannot read CorgiSNPs full.csv %s (%s); skipped", location, error)
    assign_references(wides, clade_sets)

    gvcfs = vcf.VcfIndex(staged("gvcfs", locations["gvcfs"]), GVCF_LABEL, data.linker)
    corgi_vcfs = vcf.VcfIndex(staged("corgi_vcfs", locations["corgi_vcfs"]), CORGI_VCF_LABEL)

    out = []
    for snp_group in plan_snp_comparisons(acc_rows, prec_rows, wides, clade_sets, data.myco_clades, data.linker):
        accuracy = snp_group.component == "accuracy"
        clade_set = snp_group.clade_set
        if accuracy and clade_set.error:  # its VCF header could not be read
            for i, _ in snp_group.items:
                acc_rows[i].update(unavailable(clade_set.clade, clade_set.error))
            continue
        wide_a, wide_b = snp_group.wide_a, snp_group.wide_b
        group = {
            "id": "{}_{}".format(snp_group.component, len(out) + 1), "component": snp_group.component,
            "clade": clade_set.clade if clade_set else None,
            "clade_index": clade_sets.index(clade_set) if clade_set else None,
            "full_a": wide_a.index if wide_a else None, "full_b": wide_b.index,
            "location_a": "{} MycoSNP conversion".format(clade_set.clade) if accuracy else wide_a.location,
            "location_b": wide_b.location, "comparisons": [], "gvcfs": [], "corgi_vcfs": []}
        candidate_gvcfs, candidate_corgi_vcfs = set(), set()
        for i, comp in snp_group.items:
            item = {"row": i, "id": comp.comp_id, "col_a": comp.col_a, "col_b": comp.col_b, "mask": None}
            if accuracy:
                row = acc_rows[i]
                item.update(sample=row["sample"], snp_reference=row["snp_reference"])
                names = [comp.col_a, row["sample"]]
                if args.gvcf_mask:
                    found, note = gvcfs.find(names, row["sample"], clade_set.contigs)
                    if found is None:
                        LOG.warning("No MycoSNP gVCF for %s; its SNP comparison is not masked", row["sample"])
                    item["mask"] = {"gvcf": gvcfs.files.index(found) if found else None, "note": note,
                                    "location": found.location if found else ""}
                candidate_gvcfs.update(f.location for hits, _ in gvcfs.candidates(names, row["sample"]) for f in hits)
                candidate_corgi_vcfs.update(f.location for hits, _ in corgi_vcfs.candidates([comp.col_b], None)
                                            for f in hits)
            group["comparisons"].append(item)
        if accuracy:
            group["contigs"] = sorted(clade_set.contigs)
            group["has_corgi_vcfs"] = bool(corgi_vcfs.files)
            group["gvcfs"] = [i for i, f in enumerate(gvcfs.files) if f.location in candidate_gvcfs]
            group["corgi_vcfs"] = [i for i, f in enumerate(corgi_vcfs.files) if f.location in candidate_corgi_vcfs]
            group["gvcf_locations"] = [gvcfs.files[i].location for i in group["gvcfs"]]
            group["corgi_vcf_locations"] = [corgi_vcfs.files[i].location for i in group["corgi_vcfs"]]
        out.append(group)
    return out


def unavailable(clade: str, error: str) -> Dict[str, str]:
    return {"snp_status": "mycosnp_vcf_unavailable", "snp_detail": "{}: {}".format(clade, error)}


# ---------------------------------------------------------------------------
# convert, mask
# ---------------------------------------------------------------------------

def convert(args) -> None:
    """A VCF the converter cannot handle is reported for that clade's samples; it does not stop the
    validation. A converter killed by a signal (e.g. out of memory) fails the task so it is retried."""
    error = None
    try:
        clade_set = load_clade_sets([(args.clade, args.vcf, args.reference)])[0]
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            convert_myco_vcf(clade_set, os.path.join(SNPDISTS_DIR, CONVERTER_NAME), args.min_depth,
                             "mycosnp_full.csv", tmp)
    except subprocess.CalledProcessError as failure:
        if failure.returncode < 0:
            raise SystemExit(128 - failure.returncode)
        if failure.returncode == 128 + signal.SIGKILL:
            raise SystemExit(failure.returncode)
        error = "conversion failed: the converter exited with status {}".format(failure.returncode)
    except (ValueError, EOFError) as failure:
        error = "conversion failed: {}".format(failure)
    if error:
        LOG.error("%s MycoSNP VCF unusable (%s); its samples are reported as missing", args.clade, error)
        open("mycosnp_full.csv", "w").close()
    write_json("convert.json", {"error": error})


def mask(args) -> None:
    result = {"sample": args.sample, "error": None, "mask": None}
    try:
        gvcf = vcf.SampleVcf(args.gvcf)
        callable_mask = vcf.CallableMask.from_vcf(gvcf, args.names, args.min_depth, args.gvcf_min_gq,
                                                  args.gvcf_block_depth)
        result["mask"] = callable_mask.to_json()
        LOG.info("%s: %s", args.sample, callable_mask.describe())
    except (OSError, ValueError, EOFError, IndexError, KeyError) as error:
        result["error"] = str(error)
        LOG.error("Cannot read MycoSNP gVCF %s (%s); %s not masked", args.gvcf, error, args.sample)
    write_json("mask.json", result)


# ---------------------------------------------------------------------------
# compare, evidence
# ---------------------------------------------------------------------------

def apply_mask(comp: SnpComparison, item: Dict, masks: Dict[str, Dict], contigs: set) -> None:
    planned = item["mask"]
    if planned is None:
        return
    if planned["gvcf"] is None:
        comp.mask_status, comp.mask_detail = "no_gvcf", "no gVCF found; MycoSNP calls not masked"
        return
    location, result = planned["location"], masks[item["sample"]]
    if result["error"] is not None:
        comp.mask_status, comp.mask_detail = "gvcf_unreadable", "{}: {}".format(location, result["error"])
        return
    callable_mask = vcf.CallableMask.from_json(location, result["mask"], 0, 0, "")
    if contigs and not callable_mask.contigs() & contigs:
        comp.mask_status = "gvcf_wrong_reference"
        comp.mask_detail = "{} has no contigs of the comparison reference; not masked".format(location)
        LOG.warning("%s: %s", item["sample"], comp.mask_detail)
        return
    note = planned["note"]
    comp.mask, comp.mask_status = callable_mask.cursor(), "applied"
    comp.mask_detail = "{} ({}){}".format(location, callable_mask.describe(), "; " + note if note else "")


def compare(args) -> None:
    group = read_json(args.group)
    accuracy = group["component"] == "accuracy"
    result = {"id": group["id"], "component": group["component"], "error": None, "comparisons": []}
    details = "{}.differences.csv".format(group["id"])
    with open(details, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=DETAIL_FIELDS)
        writer.writeheader()
        if args.convert_status:
            result["error"] = read_json(args.convert_status)["error"]
        if result["error"] is None:
            upstream = load_module(os.path.join(SNPDISTS_DIR, COMPARER_NAME), "compare_mycosnp_corgisnps")
            masks = {m["sample"]: m for m in (read_json(path) for path, _ in staged("masks"))}
            comps = []
            for item in group["comparisons"]:
                comp = SnpComparison(item["id"], group["component"], item["col_a"], item["col_b"], collect=accuracy)
                apply_mask(comp, item, masks, set(group.get("contigs", ())))
                comps.append(comp)
            force_n_a = upstream.MYCO_FORCE_N_FILTER if accuracy else upstream.CORGI_FORCE_N_FILTER
            SnpEngine(upstream, args.progress_every, writer).run_group(
                args.file_a, args.file_b, force_n_a, upstream.CORGI_FORCE_N_FILTER, comps)
            for item, comp in zip(group["comparisons"], comps):
                comp.status = comp.status.replace(args.file_a, group["location_a"]).replace(
                    args.file_b, group["location_b"])
                result["comparisons"].append(dict({k: getattr(comp, k) for k in RESULT_FIELDS}, row=item["row"]))
    if result["error"] is not None:
        result["unavailable"] = [item["row"] for item in group["comparisons"]]
        result["row_update"] = unavailable(group["clade"], result["error"])
    write_json("{}.result.json".format(group["id"]), result)


def restore(group_item: Optional[Dict], component: str, data: Dict) -> SnpComparison:
    """The SnpComparison a compare task wrote."""
    item = group_item or {"id": "", "col_a": "", "col_b": ""}
    comp = SnpComparison(item["id"], component, item["col_a"], item["col_b"])
    for name in RESULT_FIELDS:
        setattr(comp, name, data[name])
    return comp


def collect_evidence(args) -> None:
    group, result = read_json(args.group), read_json(args.result)
    linker = SampleLinker(read_key(args.key).keys(), args.sample_regex)
    gvcfs = vcf.VcfIndex(staged("gvcfs", group["gvcf_locations"]), GVCF_LABEL, linker)
    corgi_vcfs = (vcf.VcfIndex(staged("corgi_vcfs", group["corgi_vcf_locations"]), CORGI_VCF_LABEL)
                  if group["has_corgi_vcfs"] else None)
    items = {item["row"]: item for item in group["comparisons"]}
    out = []
    for data in result["comparisons"]:
        item = items[data["row"]]
        row = {"sample": item["sample"], "snp_reference": item["snp_reference"]}
        sites, summary = evidence.build_disagreement_evidence(
            {0: row}, {0: restore(item, "accuracy", data)}, gvcfs, corgi_vcfs, args.evidence_min_gq)
        out.append({"row": data["row"], "sites": sites, "summary": summary,
                    "row_update": {k: v for k, v in row.items() if k not in ("sample", "snp_reference")}})
    write_json("{}.evidence.json".format(group["id"]), out)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

def merge_differences(groups: List[Dict], path: str) -> None:
    paths = {os.path.basename(p): p for p, _ in staged("differences")}
    with open(path, "w", newline="") as out:
        csv.writer(out).writerow(DETAIL_FIELDS)
        for group in groups:
            with open_text(paths["{}.differences.csv".format(group["id"])]) as handle:
                next(handle)
                for line in handle:
                    out.write(line)


def report(args) -> None:
    data = Inputs(args, read_json(args.locations))
    planned = read_json(args.plan)
    acc_rows, prec_rows, groups = planned["accuracy"], planned["precision"], planned["groups"]
    snps_run = planned["snps_run"]
    os.makedirs(args.outdir, exist_ok=True)
    out = lambda name: os.path.join(args.outdir, name)  # noqa: E731

    evidence_rows, evidence_summary = [], []  # type: List[Dict], List[Dict]
    if snps_run:
        results = [read_json(path) for path, _ in staged("snp_results")]
        if {r["id"] for r in results} != {g["id"] for g in groups}:
            raise SystemExit("Expected results for {} comparison group(s), found {}".format(len(groups), len(results)))
        comparisons = {"accuracy": {}, "precision": {}}  # type: Dict[str, Dict[int, SnpComparison]]
        for result in results:
            for row in result.get("unavailable", ()):
                acc_rows[row].update(result["row_update"])
            for item in result["comparisons"]:
                comparisons[result["component"]][item["row"]] = restore(None, result["component"], item)
        reports.attach_snp_results(acc_rows, comparisons["accuracy"], ("mycosnp", "corgisnps"),
                                   args.snp_diff_threshold)
        reports.attach_snp_results(prec_rows, comparisons["precision"], ("a", "b"), args.snp_diff_threshold)
        found = [item for path, _ in staged("evidence") for item in read_json(path)]
        for item in sorted(found, key=lambda e: e["row"]):
            acc_rows[item["row"]].update(item["row_update"])
            evidence_rows += item["sites"]
            evidence_summary += item["summary"]
        evidence.fill_zero(evidence_summary, (evidence.HC_PREFIX, evidence.CORGI_PREFIX))
        merge_differences(groups, out("snp_differences.csv"))

    summary = reports.build_summary(acc_rows, prec_rows, snps_run, args.snp_diff_threshold)
    if acc_rows:
        write_rows(out("accuracy_results.csv"), acc_rows)
    if prec_rows:
        write_rows(out("precision_results.csv"), prec_rows)
    write_rows(out("validation_summary.csv"), summary)
    missing = reports.build_missing_report(
        data.key, data.corgi, acc_rows, prec_rows, data.myco_clades, has_myco_summary=True, has_myco_fks1=True,
        snps_run=snps_run, snps_missing_inputs=planned["snps_missing_inputs"],
        include_qc_fail=args.include_qc_fail, pass_values=data.pass_values)
    qc_failures = reports.build_qc_report(data.all_corgi_records, data.key, data.pass_values, args.include_qc_fail)
    write_rows(out("missing_samples.csv"), missing, reports.MISSING_FIELDS)
    write_rows(out("qc_failures.csv"), qc_failures, reports.QC_FIELDS)

    # Printed to stdout, which main.nf shows at the end of the run
    reports.print_metrics(summary)
    reports.print_missing(missing, "missing_samples.csv")
    if planned["evidence"]:
        write_rows(out("snp_disagreement_evidence.csv"), evidence_rows, evidence.EVIDENCE_SITE_FIELDS)
        write_rows(out("snp_disagreement_summary.csv"), evidence_summary, evidence.EVIDENCE_SUMMARY_FIELDS)
        reports.print_evidence_summary(evidence_rows, evidence_summary, "snp_disagreement_evidence.csv",
                                       "snp_disagreement_summary.csv")
    reports.print_qc_failures(qc_failures, "qc_failures.csv")
    sys.stdout.flush()
