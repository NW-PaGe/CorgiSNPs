#!/bin/bash
# Validate one CorgiSNPs run against the MycoSNP truth dataset, in the validation Docker image.
#
# Usage: run_validation.sh TRUTH RUN OUTDIR [validate_corgisnps.py options]
#   TRUTH   MycoSNP truth dataset directory, local or s3://
#   RUN     CorgiSNPs output directory of the run to validate, local or s3://
#   OUTDIR  local directory for the validation results
#
# Optional environment:
#   IMAGE     image to run (default: public.ecr.aws/o8h2f0o1/corgisnps-validation:1.1)
#   WORK_DIR  local directory where S3 inputs are downloaded and kept for reuse (default: validation_work)
#   AWS_*     every AWS_* variable that is set (keys, session token, profile, region) is passed to the
#             container, and ~/.aws is mounted read-only, so S3 access works as it does on the host.
set -euo pipefail

IMAGE=${IMAGE:-public.ecr.aws/o8h2f0o1/corgisnps-validation:1.1}

if [ $# -lt 3 ]; then
  sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'
  exit 1
fi
TRUTH=$1
RUN=$2
OUTDIR=$3
shift 3
WORK_DIR=${WORK_DIR:-validation_work}
mkdir -p "$OUTDIR" "$WORK_DIR"

# Local folder name for an S3 location, e.g. s3://bucket/runs/run1 -> bucket_runs_run1
slug() { echo "${1#s3://}" | sed -e 's#/*$##' -e 's#[^A-Za-z0-9._-]\{1,\}#_#g'; }

args=(--rm -u "$(id -u):$(id -g)" -e HOME=/tmp
      -v "$(realpath "$OUTDIR"):/outdir" -v "$(realpath "$WORK_DIR"):/work")

# Local inputs are mounted; S3 inputs are downloaded into WORK_DIR. The truth directory is writable
# because each clade's converted MycoSNP calls are built into it once and reused by later runs.
if [[ $TRUTH != s3://* ]]; then
  args+=(-v "$(realpath "$TRUTH"):/truth")
  TRUTH=/truth
fi
if [[ $RUN != s3://* ]]; then
  args+=(-v "$(realpath "$RUN"):/run:ro")
  RUN=/run
fi

# AWS credentials: `-e NAME` copies the value from this shell without putting it on the command line
for var in $(compgen -e | grep '^AWS_' || true); do
  args+=(-e "$var")
done
if [ -d "$HOME/.aws" ]; then
  args+=(-v "$HOME/.aws:/tmp/.aws:ro")
fi

exec docker run "${args[@]}" "$IMAGE" \
  --truth "$TRUTH" \
  --truth-local "/work/truth/$(slug "$TRUTH")" \
  --corgi "$RUN" \
  --corgi-local "/work/runs/$(slug "$RUN")" \
  --outdir /outdir \
  --snp-details \
  "$@"
