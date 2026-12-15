#!/bin/bash
# Validate one CorgiSNPs run against the MycoSNP truth dataset.
#
# Usage: run_validation.sh TRUTH RUN OUTDIR [validate_corgisnps.py options]
#   TRUTH   MycoSNP truth dataset directory, local or s3://
#   RUN     CorgiSNPs output directory of the run to validate, local or s3://
#   OUTDIR  where the validation results are written
#
# Optional environment:
#   WORK_DIR  where S3 inputs are downloaded and kept for reuse (default: validation_work)
set -euo pipefail

if [ $# -lt 3 ]; then
  sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'
  exit 1
fi
TRUTH=$1
RUN=$2
OUTDIR=$3
shift 3
WORK_DIR=${WORK_DIR:-validation_work}

# Local folder name for an S3 location, e.g. s3://bucket/runs/run1 -> bucket_runs_run1
slug() { echo "${1#s3://}" | sed -e 's#/*$##' -e 's#[^A-Za-z0-9._-]\{1,\}#_#g'; }

python3 "$(dirname "$0")/validate_corgisnps.py" \
  --truth "$TRUTH" \
  --truth-local "${WORK_DIR}/truth/$(slug "$TRUTH")" \
  --corgi "$RUN" \
  --corgi-local "${WORK_DIR}/runs/$(slug "$RUN")" \
  --outdir "$OUTDIR" \
  --snp-details \
  "$@"
