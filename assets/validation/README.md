# CorgiSNPs validation

Validates CorgiSNPs against MycoSNP (accuracy) and against itself across runs (precision): clade,
FKS1 hotspot mutations and genome-wide SNPs.

## Run

```bash
# Truth dataset and CorgiSNPs output directories can each be local or on S3
TRUTH=s3://bucket/truth_dataset bash script/run_validation.sh validation_out \
    s3://bucket/corgisnps/run1 s3://bucket/corgisnps/run2
```

or directly:

```bash
python3 script/validate_corgisnps.py --truth truth_dataset --corgi corgi_run1/ corgi_run2/ \
    --outdir validation_out --snp-details
```

Only the files the validation reads are downloaded from S3, and only when not already present and
current. The first run against a truth dataset builds each clade's MycoSNP results once:

| Built file | Location |
|---|---|
| Converted MycoSNP calls | `<truth>/clade-specific/<clade>/mycosnp_full.csv` (+ `.build.json` record) |
| Per-sample gVCF callability masks | `<truth>/validation_cache/` |

Later runs reuse them; a file is rebuilt only when its inputs or settings change.

## Inputs

**Truth dataset** (`--truth`; layout in `corgisnps_validation/sources.py`)

```
validation_key.csv
myco_variants.csv                       optional: clade -> reference file name (else script/myco_variants.csv)
clade-specific/<clade>/<reference>.fna
clade-specific/<clade>/results/combined/finalfiltered/finalfiltered.vcf.gz
clade-specific/<clade>/results/samples/<sample>/variant_calling/haplotypecaller/<sample>.g.vcf.gz
fks1/.../*_fks1.csv
pre-mycosnp/.../pre-mycosnp-summary.csv
```

**CorgiSNPs output directory** (`--corgi`, one or more): `*CorgiSNPs-summary.csv`, `*_full.csv.gz`
and the per-sample tagged VCFs (`--corgi-vcf-include`, default `*tagged*.vcf.gz`).

Explicit options (`--key`, `--myco-summary`, `--myco-fks1`, `--myco-variants`, `--myco-gvcf-dir`,
`--corgi-summary`, `--corgi-full`, `--corgi-vcf`) still work and override what is found.

## Outputs (`--outdir`)

| File | Contents |
|---|---|
| `validation_summary.csv` | agreements / comparisons per metric |
| `accuracy_results.csv`, `precision_results.csv` | one row per sample / replicate pair |
| `snp_differences.csv` | every SNP difference (`--snp-details`) |
| `snp_disagreement_evidence.csv` | read evidence from both pipelines at each accuracy SNP difference |
| `snp_disagreement_summary.csv` | evidence assessments counted per sample |
| `missing_samples.csv`, `qc_failures.csv` | samples excluded from comparisons, and why |

MycoSNP positions where the sample's gVCF has fewer than `--min-depth` (10) reads or no genotype
are treated as N and not compared. See `python3 script/validate_corgisnps.py --help` for all options.

## Code

`validate_corgisnps.py` is the entry point; the work is in `corgisnps_validation/` (see its
`__init__.py` for what each module does). `mycosnp_corgisnps_snpdists/` holds the upstream
converter and comparison rules, unchanged.
