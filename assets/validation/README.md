# CorgiSNPs validation

Validates one CorgiSNPs run against MycoSNP, the reference ("truth") pipeline, and against itself:

- **Accuracy**: for each accuracy sample, does CorgiSNPs report the same clade, FKS1 hotspot
  mutations and genome-wide SNPs as MycoSNP?
- **Precision**: for each precision sample sequenced more than once in the run, do its CorgiSNPs
  replicates agree with each other?

Each run is validated on its own. To compare runs, validate each one against the same truth
dataset and compare their `validation_summary.csv` files.

## Quick start

Needs Nextflow 25.10 or later and Docker (or Singularity, Apptainer, Podman or Conda).

```bash
# From a clone of this repository. truth and corgi can each be a local directory or s3://
nextflow -C assets/validation/nextflow.config run assets/validation \
    -profile docker \
    --truth s3://bucket/truth_dataset \
    --corgi s3://bucket/corgisnps/run1 \
    --outdir results/run1 \
    -resume
```

`-C` makes Nextflow read only the validation's settings. Without it, launching from the repository
root also loads the CorgiSNPs pipeline's own `nextflow.config`, which does not work here.

`--truth` and `--corgi` are the only inputs. Every file the validation uses is found inside them,
so nothing else needs to be given. The truth dataset and the run are never written to.

### Options

| Option | Default | Meaning |
|---|---|---|
| `--qc_pass_values` | `PASS` | `qc_status` values that pass, comma-separated |
| `--include_qc_fail` | `false` | keep CorgiSNPs samples failing QC |
| `--sample_regex` | | regex with a `(?P<sample>...)` group to extract sample names |
| `--keep_synonymous` | `false` | keep synonymous MycoSNP FKS1 changes |
| `--skip_snps` | `false` | skip the genome-wide SNP comparisons |
| `--min_depth` | `10` | minimum depth for MycoSNP calls |
| `--snp_diff_threshold` | `10` | a sample or pair agrees with fewer differences than this |
| `--gvcf_mask` | `true` | treat positions a MycoSNP gVCF could not call as N |
| `--gvcf_min_gq` | `1` | gVCF records with GQ below this are masked |
| `--gvcf_block_depth` | `min` | depth of gVCF reference blocks: `min` or `median` |
| `--evidence_min_gq` | `20` | evidence report: genotypes with GQ below this are low confidence |
| `--container` | see `nextflow.config` | container image |

A misspelled or invalid option stops the run before any work is done.

## Setting up

### 1. The truth dataset

A directory (local or S3) holding the MycoSNP results for the validation samples and the key
saying how each sample is used. Set it up once and reuse it for every run:

```
truth_dataset/
├── validation_key.csv                       which samples to validate, and how (below)
├── myco_variants.csv                        optional: clade -> reference file name
│                                            (default: myco_variants.csv in this directory)
├── pre-mycosnp/<...>pre-mycosnp-summary.csv MycoSNP clade calls (Sample, Subtype_Closest_Match)
├── fks1/<...>_fks1.csv                      MycoSNP FKS1 variants (sample_id, region, mutation)
└── clade-specific/<clade dir>/              one per clade, e.g. clade_I/
    ├── <reference>.fna[.gz]                 the reference named in myco_variants.csv
    └── results/
        ├── combined/finalfiltered/finalfiltered.vcf.gz
        └── samples/<sample>/variant_calling/haplotypecaller/<sample>.g.vcf.gz
```

The `clade-specific/` directories are a MycoSNP run per clade, with each clade's samples aligned
to that clade's reference. The HaplotypeCaller gVCFs are optional. When they are present, the
validation uses them to tell where MycoSNP had enough reads to make a call (see the process below).

**`validation_key.csv`** lists every sample to validate:

```csv
sample,component,analyses
AR1101,accuracy,all
AR1102,both,clade;snps
AR1103,precision,fks1
```

| Column | Values |
|---|---|
| `sample` | the sample's base name as MycoSNP reports it |
| `component` | `accuracy`, `precision` or `both` |
| `analyses` | any of `clade`, `fks1`, `snps` separated by `;`, or `all` (blank means all) |

Several rows for the same sample are combined, so a sample can be used for different analyses in
each component.

### 2. The CorgiSNPs run

The run's CorgiSNPs output directory, as written by the pipeline. The validation searches it for:

- `*CorgiSNPs-summary.csv` (QC status, clade, FKS1 calls)
- `*_full.csv.gz` (genome-wide calls, one file per clade reference)
- `*tagged*.vcf.gz` (per-sample VCFs, used as read evidence for SNP differences)

CorgiSNPs sample names are linked to key samples by prefix or suffix. A name matches when it
equals a key sample, or starts or ends with it next to `-`, `_` or `.`. For example
`AR1101-WA-SH1347-260918` links to `AR1101`. If your names don't follow this, pass
`--sample_regex` with a `(?P<sample>...)` group.

**Precision replicates** are samples that appear more than once in the run and link to the same key
sample, e.g. `AR1102-rep1` and `AR1102-rep2`.

### 3. AWS access (S3 inputs only)

Nextflow reads S3 itself, with the credentials in the `AWS_*` environment variables or `~/.aws`.
Only the files the validation reads are downloaded, into the Nextflow work directory.

## How the process works

| Process | Runs once per | Steps below |
|---|---|---|
| `PLAN_COMPARISONS` | validation | 2–5, and which files are compared in 6 |
| `CONVERT_MYCOSNP` | clade with accuracy samples to compare | 6, conversion |
| `MASK_GVCF` | accuracy sample | 6, masking |
| `COMPARE_SNPS` | clade, separately for accuracy and precision | 6, comparison |
| `COLLECT_EVIDENCE` | clade with accuracy samples to compare | 7 |
| `REPORT` | validation | 8 |

1. **Locate inputs.** Find the files above in the truth dataset and the run.
2. **Link samples.** Match CorgiSNPs and MycoSNP sample names to the key samples.
3. **Apply QC.** CorgiSNPs results whose `qc_status` is not `PASS` are excluded and listed in
   `qc_failures.csv`. Use `--include_qc_fail` to keep them.
4. **Choose one replicate per accuracy sample.** A run contains every sequencing attempt, so a
   sample can appear several times, including failed attempts that were sequenced again. Exactly
   one replicate per accuracy sample is compared to MycoSNP, chosen after QC:
   - Replicates failing QC are failed attempts and are set aside.
   - Of the replicates that pass, the first CorgiSNPs sample name in natural sort order is used,
     so numbers sort as numbers (`-rep2` before `-rep10`). The choice depends only on the names,
     not on file order or results.
   - A sample with no passing replicate has no successful attempt. It is excluded from accuracy
     and listed in `missing_samples.csv`. A successful validation needs a QC-passing replicate of
     every sample.
   - `accuracy_results.csv` records the replicate used, those not used and those failing QC. All
     QC-passing replicates are still used for precision.
5. **Compare clade and FKS1.** The CorgiSNPs `subtype` is compared to the MycoSNP
   `Subtype_Closest_Match`, both normalised to `Clade <roman numeral>`. The CorgiSNPs FKS1 hotspot
   (HS1–HS3) mutations are compared to MycoSNP's as sets. Synonymous MycoSNP changes are dropped,
   because CorgiSNPs reports only MODERATE/HIGH impact changes.
6. **Compare SNPs** (clade-specific).
   - **Convert MycoSNP calls.** Each clade's MycoSNP `finalfiltered.vcf.gz` is converted into the
     same per-position table as CorgiSNPs' `full.csv`, against that clade's reference. This uses
     the unchanged upstream converter in `bin/mycosnp_corgisnps_snpdists/`.
   - **Mask low-coverage positions.** Positions where the sample's MycoSNP gVCF has fewer than
     `--min_depth` (10) reads or no genotype are set to N, because MycoSNP made no real call there.
   - **Compare.** Every position is compared: accuracy compares the chosen
     CorgiSNPs replicate to MycoSNP, and precision compares each pair of replicates. A sample or
     pair agrees when it has fewer than `--snp_diff_threshold` (10) alt-allele differences.
   - **Reference mismatches.** A sample placed on different clade references by the two pipelines
     is reported, not compared.
7. **Gather evidence.** For each accuracy SNP difference, the read evidence from the MycoSNP gVCF
   and the CorgiSNPs VCF is written side by side, with an assessment of which call it supports.
8. **Report.** Everything is written to `--outdir`. Samples missing an input are listed with the reason
   in `missing_samples.csv`; they are never dropped silently.

### Reused work

With `-resume`, Nextflow reuses every finished step whose inputs, settings and scripts are unchanged.
Validating another CorgiSNPs run against the same truth dataset therefore skips the MycoSNP
conversions and gVCF masks already made. Launch from the same directory and keep its `work/` and
`.nextflow/` directories for this to apply.

Files the earlier `run_validation.sh` left in a truth dataset (`clade-specific/*/mycosnp_full.csv*`,
`validation_cache/`) are no longer used and can be deleted.

### AWS Batch

Add your executor settings with `-c your.config` and use an `s3://` work directory. AWS Batch cannot
clear the entrypoint of the published image (`corgisnps-validation:1.0`), so build an image from the
`Dockerfile` here, which has none, push it to your registry and pass it with `--container`.

## Troubleshooting

When a step fails, Nextflow prints its command, its error output and its work directory. To rerun it
on its own, `cd` to that directory and run `bash .command.run`. `.command.err` holds the step's log;
add `--log_level DEBUG` for more detail.

A MycoSNP VCF that cannot be read or converted does not stop the validation: that clade's samples
are listed in `missing_samples.csv`.

## Outputs (`--outdir`)

| File | Contents |
|---|---|
| `validation_summary.csv` | agreements / comparisons for each metric: the headline results |
| `accuracy_results.csv` | one row per accuracy sample: replicate used, clade, FKS1 and SNP results |
| `precision_results.csv` | one row per replicate pair |
| `snp_differences.csv` | every SNP difference |
| `snp_disagreement_evidence.csv` | read evidence from both pipelines at each accuracy SNP difference |
| `snp_disagreement_summary.csv` | evidence assessments counted per sample |
| `missing_samples.csv` | samples or analyses not compared, and why |
| `qc_failures.csv` | CorgiSNPs results failing QC |

## Files

| File | Purpose |
|---|---|
| `main.nf` | the workflow: input checks and the order of the steps |
| `modules/locate_inputs.nf` | finds the input files in the truth dataset and the run |
| `modules/processes.nf` | the processes; each runs one command of `validation_steps.py` |
| `nextflow.config` | default options, resources and container profiles |
| `bin/validation_steps.py` | command line of the steps, and how results are defined |
| `bin/corgisnps_validation/` | the implementation; see its `__init__.py` for what each module does |
| `bin/mycosnp_corgisnps_snpdists/` | upstream MycoSNP converter and comparison rules, unchanged |
| `myco_variants.csv` | default clade → reference file names |
| `Dockerfile`, `environment.yml` | the software the steps need: Python 3.11, scipy 1.11 |

scipy is pinned below 1.12 because `vcfTools.py` uses `scipy.stats.binom_test`, which scipy 1.12
removed.
