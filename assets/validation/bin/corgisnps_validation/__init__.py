"""Library behind validation_steps.py (CorgiSNPs vs MycoSNP validation).

Modules
-------
common    file I/O, CSV writing and formatting helpers shared by everything else
samples   sample key, sample-name linking, value normalisation, summary/FKS1 loaders
steps     the command each Nextflow process runs, and the files passed between them
snps      MycoSNP VCF conversion, comparison planning, genome-wide SNP comparison engine
vcf       single-sample VCF/gVCF parsing: per-site evidence and callability masks
evidence  the SNP disagreement evidence report
reports   accuracy/precision rows, summary metrics, missing-sample/QC reports, console output
"""
