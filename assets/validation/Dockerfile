# CorgiSNPs validation image
#
# Build (from assets/validation/):
#   docker build -t corgisnps-validation .
#
# The image runs validate_corgisnps.py (arguments are its options). Use run_validation.sh to run it
# with local paths mounted and AWS credentials passed in (see README.md).
#
# Python 3.11 + scipy 1.11: vcfTools.py imports scipy.stats.binom_test, which scipy removed in 1.12.
FROM python:3.11-slim

ARG SCIPY_VERSION=1.11.4
ARG AWSCLI_VERSION=1.36.*

# procps gives `ps`, which Nextflow/AWS Batch use to collect task metrics
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

# scipy: the MycoSNP converter; awscli: `aws s3 sync` for s3:// truth/CorgiSNPs inputs
RUN pip install --no-cache-dir "scipy==${SCIPY_VERSION}" "awscli==${AWSCLI_VERSION}"

WORKDIR /opt/corgisnps
COPY validate_corgisnps.py myco_variants.csv script/
COPY corgisnps_validation/ script/corgisnps_validation/
COPY mycosnp_corgisnps_snpdists/ script/mycosnp_corgisnps_snpdists/
RUN chmod +x script/validate_corgisnps.py \
    && ln -s /opt/corgisnps/script/validate_corgisnps.py /usr/local/bin/validate_corgisnps.py

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

# run_validation.sh mounts its work directory (S3 downloads) here
WORKDIR /work

ENTRYPOINT ["validate_corgisnps.py"]
