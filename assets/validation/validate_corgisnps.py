#!/usr/bin/env python3
"""
Validate one CorgiSNPs run against MycoSNP (accuracy) and against itself (precision).

Python: 3.8+; the MycoSNP converter needs scipy < 1.12 (scipy.stats.binom_test).

Components
----------
Accuracy  : each accuracy sample's CorgiSNPs result is compared to MycoSNP ("truth"). A run holds
            every sequencing attempt, so QC is assessed first and failed attempts are set aside;
            of the replicates passing QC exactly one is used, the first by natural sort of the
            CorgiSNPs sample names (e.g. S-rep2 before S-rep10). A sample with no passing replicate
            is excluded from accuracy. accuracy_results.csv lists the replicate used, those not used
            and those failing QC.
Precision : each precision sample's CorgiSNPs replicates within the run are compared pairwise.

Comparisons
-----------
Clade  : CorgiSNPs `subtype` vs MycoSNP `Subtype_Closest_Match` (normalised to "Clade <roman>").
FKS1   : set of FKS1 hotspot (HS1-HS3) protein changes. CorgiSNPs `amr_variants_target`
         vs MycoSNP combined_*_fks1.csv. A sample absent from the MycoSNP FKS1 file has no
         hotspot mutations. Agreement = identical mutation sets.
SNPs   : genome-wide per-position comparison following
         assets/validation/mycosnp_corgisnps_snpdists/compare_mycosnp_corgisnps.py. The rule
         helpers (call normalisation, FILTER parsing, difference classification) are loaded
         from that script so both tools apply identical rules.

         SNP comparisons are clade specific: the truth dataset has a MycoSNP VCF and reference
         per clade (clade-specific/<clade>/). Each clade's VCF is converted against its own reference with vcfSnpsToFasta_genomewide_fullcsv.py,
         exactly as run_mycosnp_vs_corgisnps.py does (max_amb_samples = floor(10% of that VCF's
         samples), min 1). Each CorgiSNPs full.csv (one per clade per run) is assigned to the clade
         whose reference contains its contigs. Samples are only compared between files on the same
         clade reference; a sample placed on different references by the two pipelines is reported
         as a reference_mismatch rather than compared. SNP metrics are reported pooled and per clade.

gVCF masking
------------
When the truth dataset has them, each accuracy sample's MycoSNP HaplotypeCaller gVCF (which covers every
position) decides whether MycoSNP actually made a call. MycoSNP's combined VCF only lists sites
that are variant in some sample, so the converter fills every other position with the reference
base regardless of coverage. Positions where the sample's gVCF has depth < --min-depth, no
genotype, GQ < --gvcf-min-gq, a base deleted by a called deletion, or no record at all are treated
as N for MycoSNP and skipped, exactly like other N calls. Counts are reported per sample
(snp_positions_masked_by_gvcf, snp_corgisnps_alt_masked_by_gvcf). Use --no-gvcf-mask to turn off.

Disagreement evidence
---------------------
Using the truth dataset's MycoSNP HaplotypeCaller gVCFs and the run's CorgiSNPs per-sample
VCFs (*tagged*.vcf.gz), every accuracy SNP difference is looked up in each
sample's VCF and written to snp_disagreement_evidence.csv with the read evidence from each
pipeline side by side (genotype, depth, allele depths, GQ, likelihoods, mapping quality, strand
counts, overlapping records) and an assessment of which call that evidence supports.
snp_disagreement_summary.csv counts the assessments per sample.

Reusing work across runs
------------------------
Files derived only from MycoSNP inputs (the converted MycoSNP wide CSVs and the gVCF masks) are
kept in the truth directory and reused by later runs with the same settings, so validating the
next CorgiSNPs run against the same truth dataset skips that work. Entries are keyed on the
inputs' paths, sizes and modification times plus every setting that affects them, so a changed
input or setting is never served stale.

Input locations
---------------
--truth and --corgi are the only inputs: the MycoSNP truth dataset and one CorgiSNPs run's output
directory, each a local directory or s3://. Every input file is found inside them (layouts:
corgisnps_validation/sources.py). An s3:// location is detected automatically: only the files the
validation reads are downloaded, into --work-dir, and only when not already up to date. A local
directory is read in place.

Each metric is reported as agreements / comparisons. A sample (accuracy) or replicate pair
(precision) agrees on SNPs when it has fewer than --snp-diff-threshold (default 10) total
alt-allele differences.

Sample key
----------
sample,component,analyses. The optional `analyses` column (clade, fks1, snps, ';'-separated, or
'all'; blank = all) limits which comparisons a sample contributes to, so each analysis can use
its own sample set (e.g. precision clade+SNPs on one set of samples, precision FKS1 on another).
Rows for the same sample are combined.

Sample linking
--------------
Key samples are the "base" names (as MycoSNP reports them). A name from any input links to a key
sample when it equals it, or starts/ends with it followed/preceded by one of - _ . (so
"AR1101-WA-SH1347-260918" -> "AR1101"). The longest matching key wins. Use --sample-regex with
a named group "sample" to override.
"""

import argparse
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from corgisnps_validation import evidence, reports, sources  # noqa: E402
from corgisnps_validation.cache import Cache  # noqa: E402
from corgisnps_validation.common import LOG, write_rows  # noqa: E402
from corgisnps_validation.samples import (SampleLinker, key_wants, load_corgi_summaries, load_myco_fks1,  # noqa: E402
                                          load_myco_summary, read_key)
from corgisnps_validation.snps import (COMPARER_NAME, CONVERTER_NAME, load_clade_sets,  # noqa: E402
                                       run_snp_comparisons)

SCRIPT_DIR = os.path.dirname(os.path.realpath(__file__))
DEFAULT_SNPDISTS_DIR = os.path.join(SCRIPT_DIR, "mycosnp_corgisnps_snpdists")
DEFAULT_REFERENCES = os.path.join(SCRIPT_DIR, "myco_variants.csv")
CORGI_VCF = "*tagged*.vcf.gz"  # CorgiSNPs per-sample VCFs used as read evidence
MYCO_GVCF_PATTERNS = ["*.g.vcf.gz"]


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group("inputs (each a local directory or s3://; S3 inputs are downloaded as needed)")
    g.add_argument("--truth", required=True, help="MycoSNP truth dataset (layout: corgisnps_validation/sources.py)")
    g.add_argument("--corgi", required=True, help="CorgiSNPs output directory of the run to validate")
    g.add_argument("--work-dir", default="validation_work",
                   help="Where S3 inputs are downloaded and kept for reuse by later runs (default: %(default)s)")

    g = p.add_argument_group("gVCF masking of MycoSNP calls (when the truth dataset has gVCFs)")
    g.add_argument("--no-gvcf-mask", action="store_true",
                   help="Do not use the gVCFs to turn uncallable MycoSNP positions into N (evidence report only)")
    g.add_argument("--gvcf-min-gq", type=int, default=1,
                   help="gVCF records with GQ below this count as 'no call' and are masked. The default 1 masks "
                        "only GQ=0 (no confidence either way); use 20 for GATK's usual threshold (default: 1)")
    g.add_argument("--gvcf-block-depth", choices=("min", "median"), default="min",
                   help="Depth used for gVCF reference blocks: MIN_DP (every base in the block) or DP (the "
                        "block's median). Depth below --min-depth masks the block (default: min)")
    g.add_argument("--evidence-min-gq", type=int, default=20,
                   help="Evidence report: genotypes with GQ below this are assessed as low confidence (default: 20)")

    g = p.add_argument_group("options")
    g.add_argument("--outdir", default="corgisnps_validation", help="Output directory")
    g.add_argument("--snpdists-dir", default=DEFAULT_SNPDISTS_DIR,
                   help="Directory with {} and {} (default: %(default)s)".format(CONVERTER_NAME, COMPARER_NAME))
    g.add_argument("--min-depth", type=int, default=10,
                   help="Minimum depth for MycoSNP calls: converter --min_depth and the gVCF mask (default: 10)")
    g.add_argument("--qc-pass-values", nargs="+", default=["PASS"], help="qc_status values that pass (default: PASS)")
    g.add_argument("--include-qc-fail", action="store_true", help="Do not exclude CorgiSNPs samples failing QC")
    g.add_argument("--keep-synonymous", action="store_true",
                   help="Keep synonymous MycoSNP FKS1 changes (CorgiSNPs reports only MODERATE/HIGH impact)")
    g.add_argument("--sample-regex", help="Regex with (?P<sample>...) to extract base sample names")
    g.add_argument("--snp-diff-threshold", type=int, default=10,
                   help="A sample (or replicate pair) agrees on SNPs when its total alt-allele differences "
                        "are fewer than this (default: 10)")
    g.add_argument("--skip-snps", action="store_true", help="Skip genome-wide SNP comparisons")
    g.add_argument("--snp-details", action="store_true", help="Write one row per SNP difference")
    g.add_argument("--progress-every", type=int, default=2000000, help="Log SNP progress every N rows (0 = off)")
    g.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    args = p.parse_args(argv)
    resolve_locations(args)
    return args


def resolve_locations(args: argparse.Namespace) -> None:
    """Find every input inside --truth and --corgi, downloading S3 inputs into --work-dir as needed."""
    truth = sources.resolve_truth(args.truth, sources.mirror_path(args.work_dir, "truth", args.truth),
                                  DEFAULT_REFERENCES)
    args.key = truth.key
    args.myco_summary = truth.myco_summary
    args.myco_fks1 = truth.myco_fks1
    args.clades = truth.clades
    args.myco_gvcf_dir = truth.gvcf_dirs
    args.cache_dir = truth.cache_dir

    corgi = sources.resolve_corgi(args.corgi, sources.mirror_path(args.work_dir, "runs", args.corgi),
                                  [CORGI_VCF])
    args.corgi_summary = corgi.summaries
    args.corgi_full = corgi.full_csvs
    args.corgi_vcf = corgi.vcfs


def run_snps(args, wants, acc_rows, prec_rows, myco_clades, linker):
    """Genome-wide SNP comparisons; adds SNP columns to the rows.

    Returns (evidence rows, evidence summary rows) when the disagreement evidence report applies."""
    accuracy_snps = wants("accuracy", "snps")
    clade_sets = load_clade_sets(args.clades)
    cache = Cache(args.cache_dir)

    gvcfs = evidence.index_vcfs(args.myco_gvcf_dir if accuracy_snps else [], MYCO_GVCF_PATTERNS,
                                "MycoSNP HaplotypeCaller gVCF", linker)
    masker = None
    if gvcfs is not None and not args.no_gvcf_mask:
        masker = evidence.make_masker(gvcfs, acc_rows, cache, args.min_depth, args.gvcf_min_gq,
                                      args.gvcf_block_depth)
    want_evidence = accuracy_snps and bool(args.myco_gvcf_dir or args.corgi_vcf)

    results = run_snp_comparisons(
        acc_rows, prec_rows, args.corgi_full, clade_sets, myco_clades, linker, args.snpdists_dir, cache,
        args.min_depth, args.progress_every,
        os.path.join(args.outdir, "snp_differences.csv") if args.snp_details else None,
        want_evidence, masker, build_all=True)
    reports.attach_snp_results(acc_rows, results.accuracy, ("mycosnp", "corgisnps"), args.snp_diff_threshold)
    reports.attach_snp_results(prec_rows, results.precision, ("a", "b"), args.snp_diff_threshold)

    if not want_evidence:
        return None
    corgi_vcfs = evidence.index_vcfs(args.corgi_vcf, [CORGI_VCF], "CorgiSNPs VCF")
    return evidence.build_disagreement_evidence(acc_rows, results.accuracy, gvcfs, corgi_vcfs, args.evidence_min_gq)


def main(argv=None) -> int:
    logging.basicConfig(format="%(asctime)s %(levelname)s: %(message)s",
                        level=getattr(logging, _log_level(argv if argv is not None else sys.argv[1:])))
    args = parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    out = lambda name: os.path.join(args.outdir, name)  # noqa: E731

    # ---- Inputs ----------------------------------------------------------
    key = read_key(args.key)
    linker = SampleLinker(key.keys(), args.sample_regex)
    wants = lambda component, analysis: key_wants(key, component, analysis)  # noqa: E731
    pass_values = {v.strip().upper() for v in args.qc_pass_values}
    corgi, all_corgi_records = load_corgi_summaries(args.corgi_summary, linker)
    myco_clades = load_myco_summary(args.myco_summary, linker)
    myco_fks1 = load_myco_fks1(args.myco_fks1, linker, args.keep_synonymous)

    # ---- Comparisons -----------------------------------------------------
    acc_rows = reports.build_accuracy_rows(key, corgi, myco_clades, myco_fks1, bool(args.myco_fks1),
                                           pass_values, args.include_qc_fail)
    prec_rows = reports.build_precision_rows(key, corgi, pass_values, args.include_qc_fail)

    snps_requested = not args.skip_snps and (wants("accuracy", "snps") or wants("precision", "snps"))
    snps_run = snps_requested and bool(args.corgi_full)
    if snps_requested and not args.corgi_full:
        LOG.warning("No CorgiSNPs full.csv files in the run; skipping SNP comparisons")
    evidence_report = run_snps(args, wants, acc_rows, prec_rows, myco_clades, linker) if snps_run else None

    # ---- Outputs ---------------------------------------------------------
    summary = reports.build_summary(acc_rows, prec_rows, snps_run, args.snp_diff_threshold)
    if acc_rows:
        write_rows(out("accuracy_results.csv"), acc_rows)
    if prec_rows:
        write_rows(out("precision_results.csv"), prec_rows)
    write_rows(out("validation_summary.csv"), summary)

    missing = reports.build_missing_report(
        key, corgi, acc_rows, prec_rows, myco_clades, has_myco_summary=bool(args.myco_summary),
        has_myco_fks1=bool(args.myco_fks1), snps_run=snps_run,
        snps_missing_inputs=snps_requested and not args.corgi_full,
        include_qc_fail=args.include_qc_fail, pass_values=pass_values)
    qc_failures = reports.build_qc_report(all_corgi_records, key, pass_values, args.include_qc_fail)
    write_rows(out("missing_samples.csv"), missing, reports.MISSING_FIELDS)
    write_rows(out("qc_failures.csv"), qc_failures, reports.QC_FIELDS)

    reports.print_metrics(summary)
    reports.print_missing(missing, out("missing_samples.csv"))
    if evidence_report is not None:
        rows, per_sample = evidence_report
        write_rows(out("snp_disagreement_evidence.csv"), rows, evidence.EVIDENCE_SITE_FIELDS)
        write_rows(out("snp_disagreement_summary.csv"), per_sample, evidence.EVIDENCE_SUMMARY_FIELDS)
        reports.print_evidence_summary(rows, per_sample, out("snp_disagreement_evidence.csv"),
                                       out("snp_disagreement_summary.csv"))
    reports.print_qc_failures(qc_failures, out("qc_failures.csv"))
    return 0


def _log_level(argv) -> str:
    """--log-level, read before full parsing so logging is set up while inputs are located."""
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    return pre.parse_known_args(argv)[0].log_level


if __name__ == "__main__":
    sys.exit(main())
