"""Library behind validate_corgisnps.py (CorgiSNPs vs MycoSNP validation).

Modules
-------
common    file I/O, CSV writing and formatting helpers shared by everything else
samples   sample key, sample-name linking, value normalisation, summary/FKS1 loaders
cache     reusable-file cache keyed on input file stamps + parameters
sources   locate (and download from S3) the inputs in a truth dataset / CorgiSNPs output directory
snps      MycoSNP VCF conversion, CorgiSNPs full.csv routing, genome-wide SNP comparison engine
vcf       single-sample VCF/gVCF parsing: per-site evidence and callability masks
evidence  gVCF masks for comparisons and the SNP disagreement evidence report
reports   accuracy/precision rows, summary metrics, missing-sample/QC reports, console output
"""
