#!/bin/bash
# Run run_validation.sh inside the validation Docker image.
#
# Usage: docker_run_validation.sh TRUTH RUN OUTDIR [validate_corgisnps.py options]
#   TRUTH   MycoSNP truth dataset directory, local or s3://
#   RUN     CorgiSNPs output directory of the run to validate, local or s3://
#   OUTDIR  local directory for the validation results
#
# Optional environment:
#   IMAGE     image to run (default: public.ecr.aws/o8h2f0o1/corgisnps-validation:1.1)
#   WORK_DIR  local directory where S3 inputs are downloaded and kept for reuse (default: ./validation_work)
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

mkdir -p "$OUTDIR" "${WORK_DIR:=validation_work}"
args=(--rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e WORK_DIR=/work
      -v "$(realpath "$OUTDIR"):/outdir" -v "$(realpath "$WORK_DIR"):/work")

# Local inputs are mounted; S3 inputs are passed as-is. The truth directory is writable because
# each clade's converted MycoSNP calls are built into it once and reused.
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

exec docker run "${args[@]}" "$IMAGE" "$TRUTH" "$RUN" /outdir "$@"
