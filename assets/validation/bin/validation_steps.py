#!/usr/bin/env python3
"""
Steps of the CorgiSNPs validation, one command per Nextflow process (see ../main.nf).

Validates one CorgiSNPs run against MycoSNP (accuracy) and against itself (precision).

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
         mycosnp_corgisnps_snpdists/compare_mycosnp_corgisnps.py. The rule
         helpers (call normalisation, FILTER parsing, difference classification) are loaded
         from that script so both tools apply identical rules.

         SNP comparisons are clade specific: the truth dataset has a MycoSNP VCF and reference
         per clade (clade-specific/<clade>/). Each clade's VCF is converted against its own reference
         with vcfSnpsToFasta_genomewide_fullcsv.py, exactly as run_mycosnp_vs_corgisnps.py does
         (max_amb_samples = floor(10% of that VCF's samples), min 1). Each CorgiSNPs full.csv (one per clade per run) is assigned to the clade
         whose reference contains its contigs. Samples are only compared between files on the same
         clade reference; a sample placed on different references by the two pipelines is reported
         as a reference_mismatch rather than compared. SNP metrics are reported pooled and per clade.

gVCF masking
------------
When the truth dataset has them, each accuracy sample's MycoSNP HaplotypeCaller gVCF (which covers every
position) decides whether MycoSNP actually made a call. MycoSNP's combined VCF only lists sites
that are variant in some sample, so the converter fills every other position with the reference
base regardless of coverage. Positions where the sample's gVCF has depth < --min_depth, no
genotype, GQ < --gvcf_min_gq, a base deleted by a called deletion, or no record at all are treated
as N for MycoSNP and skipped, exactly like other N calls. Counts are reported per sample
(snp_positions_masked_by_gvcf, snp_corgisnps_alt_masked_by_gvcf). Use --gvcf_mask false to turn off.

Disagreement evidence
---------------------
Using the truth dataset's MycoSNP HaplotypeCaller gVCFs and the run's CorgiSNPs per-sample
VCFs (*tagged*.vcf.gz), every accuracy SNP difference is looked up in each
sample's VCF and written to snp_disagreement_evidence.csv with the read evidence from each
pipeline side by side (genotype, depth, allele depths, GQ, likelihoods, mapping quality, strand
counts, overlapping records) and an assessment of which call that evidence supports.
snp_disagreement_summary.csv counts the assessments per sample.

Each metric is reported as agreements / comparisons. A sample (accuracy) or replicate pair
(precision) agrees on SNPs when it has fewer than --snp_diff_threshold (default 10) total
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
"AR1101-WA-SH1347-260918" -> "AR1101"). The longest matching key wins. Use --sample_regex with
a named group "sample" to override.
"""

import argparse
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from corgisnps_validation import steps  # noqa: E402


def parse_args(argv=None) -> argparse.Namespace:
    # Option values and defaults come from ../nextflow.config, so every option used is required here
    tables = argparse.ArgumentParser(add_help=False)
    tables.add_argument("--key", required=True, help="Sample key (validation_key.csv)")
    tables.add_argument("--locations", required=True, help="JSON lists of the inputs' original locations")
    tables.add_argument("--myco-summary", required=True, help="pre-MycoSNP summary")
    tables.add_argument("--myco-fks1", required=True, help="MycoSNP FKS1 variants")
    tables.add_argument("--qc-pass-values", required=True, help="qc_status values that pass, comma-separated")
    tables.add_argument("--include-qc-fail", action="store_true")
    tables.add_argument("--keep-synonymous", action="store_true")
    tables.add_argument("--sample-regex")

    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    commands = p.add_subparsers(dest="command", required=True)

    c = commands.add_parser("plan", parents=[tables], help="Link samples, apply QC and plan the comparisons")
    c.add_argument("--skip-snps", action="store_true")
    c.add_argument("--gvcf-mask", action="store_true", help="Mask MycoSNP calls with their gVCFs")
    c.set_defaults(run=steps.plan)

    c = commands.add_parser("convert", help="Convert one clade's MycoSNP VCF to a wide CSV")
    c.add_argument("--clade", required=True)
    c.add_argument("--vcf", required=True)
    c.add_argument("--reference", required=True)
    c.add_argument("--min-depth", type=int, required=True)
    c.set_defaults(run=steps.convert)

    c = commands.add_parser("mask", help="Find the positions one MycoSNP gVCF could not call")
    c.add_argument("--sample", required=True)
    c.add_argument("--names", nargs="+", required=True, help="Sample column to read, in order of preference")
    c.add_argument("--gvcf", required=True)
    c.add_argument("--min-depth", type=int, required=True)
    c.add_argument("--gvcf-min-gq", type=int, required=True)
    c.add_argument("--gvcf-block-depth", choices=("min", "median"), required=True)
    c.set_defaults(run=steps.mask)

    c = commands.add_parser("compare", help="Compare one group of samples genome-wide")
    c.add_argument("--group", required=True, help="The group from plan.json")
    c.add_argument("--file-a", required=True)
    c.add_argument("--file-b", required=True)
    c.add_argument("--convert-status", help="convert.json, when file A is a MycoSNP conversion")
    c.add_argument("--progress-every", type=int, default=2000000, help="Log progress every N rows (0 = off)")
    c.set_defaults(run=steps.compare)

    c = commands.add_parser("evidence", help="Look up one group's accuracy differences in both pipelines' VCFs")
    c.add_argument("--group", required=True)
    c.add_argument("--result", required=True)
    c.add_argument("--key", required=True)
    c.add_argument("--sample-regex")
    c.add_argument("--evidence-min-gq", type=int, required=True)
    c.set_defaults(run=steps.collect_evidence)

    c = commands.add_parser("report", parents=[tables], help="Write the validation reports")
    c.add_argument("--plan", required=True)
    c.add_argument("--outdir", required=True)
    c.add_argument("--snp-diff-threshold", type=int, required=True)
    c.set_defaults(run=steps.report)
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    logging.basicConfig(format="%(asctime)s %(levelname)s: %(message)s", level=getattr(logging, args.log_level))
    args.run(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
