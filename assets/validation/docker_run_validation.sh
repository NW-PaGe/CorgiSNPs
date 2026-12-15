#!/bin/bash
# Run the CorgiSNPs validation inside its Docker image.
#
# Usage: docker_run_validation.sh OUTDIR CORGISNPS_DIR [CORGISNPS_DIR ...]
#   Same arguments as run_validation.sh. Local paths must be inside WORKDIR (default: current
#   directory), which is mounted at /data in the container; give them relative to WORKDIR.
#
# Optional environment (passed through to the container):
#   IMAGE        Docker image to run (default: the IMAGE line below)
#   WORKDIR      host directory mounted at /data (default: current directory)
#   TRUTH, TRUTH_LOCAL, CORGI_LOCAL, CORGI_VCF   see run_validation.sh
#   AWS_*        every AWS_* variable that is set (AWS_ACCESS_KEY_ID, AWS_SECRET_ACCESS_KEY,
#                AWS_SESSION_TOKEN, AWS_PROFILE, AWS_REGION, ...) is passed into the container;
#                ~/.aws is mounted read-only if it exists.
set -euo pipefail

# TODO: replace with the image path, e.g. 123456789012.dkr.ecr.us-west-2.amazonaws.com/corgisnps-validation:1.0
IMAGE=public.ecr.aws/o8h2f0o1/corgisnps-validation:1.0

if [ "$IMAGE" = "<IMAGE_PATH>" ]; then
  echo "Set IMAGE in $0 (or export IMAGE=...) to the validation image path." >&2
  exit 1
fi
if [ $# -lt 2 ]; then
  sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'
  exit 1
fi

WORKDIR=$(cd "${WORKDIR:-$PWD}" && pwd)

docker_args=(--rm -v "${WORKDIR}:/data" -w /data -u "$(id -u):$(id -g)" -e HOME=/tmp)

for var in TRUTH TRUTH_LOCAL CORGI_LOCAL CORGI_VCF; do
  if [ -n "${!var:-}" ]; then
    docker_args+=(-e "$var")
  fi
done

# Pass every AWS_* variable set on the host (keys, session token, profile, region, ECS/IMDS
# credential settings, ...). `-e NAME` copies the value from this environment, so secrets never
# appear on the docker command line.
while IFS= read -r var; do
  docker_args+=(-e "$var")
done < <(compgen -e | grep '^AWS_' || true)

# Files that AWS_* variables point to must exist inside the container: mount them at the same path
for var in AWS_SHARED_CREDENTIALS_FILE AWS_CONFIG_FILE AWS_WEB_IDENTITY_TOKEN_FILE AWS_CA_BUNDLE; do
  if [ -n "${!var:-}" ] && [ -f "${!var}" ]; then
    docker_args+=(-v "${!var}:${!var}:ro")
  fi
done

# Default credentials/config files; HOME is /tmp in the container
if [ -d "${HOME}/.aws" ]; then
  docker_args+=(-v "${HOME}/.aws:/tmp/.aws:ro")
fi

exec docker run "${docker_args[@]}" "$IMAGE" "$@"
