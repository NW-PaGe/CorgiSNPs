# CorgiSNPs validation image: the software the pipeline's processes need. The scripts are in bin/,
# which Nextflow adds to each task.
#
# Build (from assets/validation/):
#   docker build -t corgisnps-validation .
# Use with --container corgisnps-validation
#
# Python 3.11 + scipy 1.11: vcfTools.py imports scipy.stats.binom_test, which scipy removed in 1.12.
FROM python:3.11-slim

ARG SCIPY_VERSION=1.11.4

# procps gives `ps`, which Nextflow uses to collect task metrics
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir "scipy==${SCIPY_VERSION}"
