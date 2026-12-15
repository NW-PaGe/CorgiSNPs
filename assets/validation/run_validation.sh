#!/bin/bash
# Validate one or more CorgiSNPs output directories against the MycoSNP truth dataset.
#
# Usage: run_validation.sh OUTDIR CORGISNPS_DIR [CORGISNPS_DIR ...]
#   OUTDIR         where validation results are written
#   CORGISNPS_DIR  CorgiSNPs output directory, local or s3://. Give several to validate them
#                  together (e.g. precision replicates sequenced in different runs).
#
# Only the files the validation reads are downloaded from S3, and only once; each clade's MycoSNP
# results are built once into the truth directory and reused by later runs.
#
# Optional environment:
#   TRUTH        MycoSNP truth dataset, local or s3:// (default: truth_dataset)
#   TRUTH_LOCAL  local copy of an S3 TRUTH, also where built MycoSNP files go (default: truth_dataset)
#   CORGI_LOCAL  parent directory for local copies of S3 CorgiSNPs directories (default: corgisnps_runs)
#   CORGI_VCF    which CorgiSNPs VCFs to use as SNP evidence (default: "*tagged*.vcf.gz")
set -euo pipefail

if [ $# -lt 2 ]; then
  sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'
  exit 1
fi
OUTDIR=$1
shift

python3 "$(dirname "$0")/validate_corgisnps.py" \
  --truth "${TRUTH:-truth_dataset}" \
  --truth-local "${TRUTH_LOCAL:-truth_dataset}" \
  --corgi "$@" \
  --corgi-local "${CORGI_LOCAL:-corgisnps_runs}" \
  --corgi-vcf-include "${CORGI_VCF:-*tagged*.vcf.gz}" \
  --outdir "${OUTDIR}" \
  --snp-details
