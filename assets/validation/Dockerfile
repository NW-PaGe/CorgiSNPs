# CorgiSNPs validation image
#
# Build (from assets/validation/):
#   docker build -t corgisnps-validation .
#
# The image runs run_validation.sh, so arguments are: OUTDIR CORGISNPS_DIR [CORGISNPS_DIR ...]
#   docker run --rm -v "$PWD:/data" -e TRUTH=s3://bucket/truth_dataset \
#       corgisnps-validation validation_out s3://bucket/corgisnps/run1 s3://bucket/corgisnps/run2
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

# The README calls the scripts from script/, so keep that layout
WORKDIR /opt/corgisnps
COPY run_validation.sh validate_corgisnps.py myco_variants.csv script/
COPY corgisnps_validation/ script/corgisnps_validation/
COPY mycosnp_corgisnps_snpdists/ script/mycosnp_corgisnps_snpdists/
RUN chmod +x script/run_validation.sh script/validate_corgisnps.py \
    && ln -s /opt/corgisnps/script/run_validation.sh /usr/local/bin/run_validation.sh \
    && ln -s /opt/corgisnps/script/validate_corgisnps.py /usr/local/bin/validate_corgisnps.py

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

# Relative paths (OUTDIR, truth_dataset, corgisnps_runs) resolve here; mount a host directory on it
WORKDIR /data

ENTRYPOINT ["run_validation.sh"]
