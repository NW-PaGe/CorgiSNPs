# CorgiSNPs validation

Validates one CorgiSNPs run against MycoSNP, the reference ("truth") pipeline, and against itself:

- **Accuracy**: does CorgiSNPs report the same clade, FKS1 hotspot mutations and genome-wide SNPs as
  MycoSNP for each accuracy sample?
- **Precision**: do CorgiSNPs replicates of the same sample agree with each other?

## Usage

Needs Nextflow 25.10 or later. Clone the repository, then run the validation from the directory that
contains the clone, not from inside it:

```bash
git clone https://github.com/NW-PaGe/CorgiSNPs.git

nextflow run CorgiSNPs/assets/validation \
    -profile docker \
    --truth <truth dataset> \
    --corgi <CorgiSNPs output directory> \
    --outdir <results>
```

Nextflow automatically uses the `nextflow.config` next to the validation `main.nf`. It also reads any
`nextflow.config` in the directory you run from, so running from the top of the clone loads the
CorgiSNPs pipeline's own config as well, which does not work here.

| Option | Default | Used for |
|---|---|---|
| `--qc_pass_values` | `PASS` | `qc_status` values that count as passing, comma-separated |
| `--include_qc_fail` | `false` | compare CorgiSNPs samples even if they fail QC |
| `--sample_regex` | | extracting sample names with a `(?P<sample>...)` group, instead of the [linking rule](#1-link-samples) |
| `--keep_synonymous` | `false` | keeping synonymous MycoSNP FKS1 changes in the FKS1 comparison |
| `--skip_snps` | `false` | comparing only clade and FKS1 |
| `--min_depth` | `10` | minimum MycoSNP depth, both for SNP calls and in the gVCF mask |
| `--gvcf_mask` | `true` | masking positions the MycoSNP gVCF shows were not callable |
| `--gvcf_min_gq` | `1` | minimum genotype quality (GQ) in the gVCF mask; 1 masks only GQ 0 |
| `--gvcf_block_depth` | `min` | depth used for gVCF reference blocks: `min` (`MIN_DP`) or `median` (`DP`) |
| `--snp_diff_threshold` | `10` | a sample or pair agrees on SNPs with **fewer** differences than this |
| `--evidence_min_gq` | `20` | GQ below which the evidence report calls a genotype low confidence |

## Inputs

### Truth dataset (`--truth`)

```
truth_dataset/
├── validation_key.csv
├── myco_variants.csv                        optional
├── pre-mycosnp/<...>pre-mycosnp-summary.csv
├── fks1/<...>_fks1.csv
└── clade-specific/<clade dir>/              one per clade: a MycoSNP run against that clade's reference
    ├── <reference>.fna[.gz]
    └── results/
        ├── combined/finalfiltered/finalfiltered.vcf.gz
        └── samples/<sample>/variant_calling/haplotypecaller/<sample>.g.vcf.gz
```

| File | What is read | What it is used for |
|---|---|---|
| `validation_key.csv` | `sample`, `component`, `analyses` | Which samples are validated, and in which comparisons. Samples not listed are ignored. |
| `myco_variants.csv` | `clade`, `reference` (file name only) | Which reference FASTA belongs to each clade. The directory holding that FASTA is the clade's directory. Defaults to the copy next to this README. |
| `*pre-mycosnp-summary.csv` | `Sample`, `Subtype_Closest_Match` | The true clade of each sample. |
| `*_fks1.csv` | `sample_id`, `region`, `mutation` | The true FKS1 mutations. Only rows whose region is HS1, HS2 or HS3 are used. A sample in the MycoSNP summary but not in this file is taken to have no hotspot mutations. |
| `<reference>.fna` | contig names and sequence | Contig names match each CorgiSNPs `full.csv` to a clade. The sequence gives the list of positions to compare and the reference base at each. |
| `finalfiltered.vcf.gz` | `REF`, `ALT`, `FILTER`, and each sample's `GT` and `DP` | The true SNP calls. |
| `<sample>.g.vcf.gz` | `GT`, `DP`, `MIN_DP`, `GQ`, `AD` | Where MycoSNP had enough reads to make a call ([masking](#5-mask-positions-mycosnp-could-not-call)). Also the MycoSNP side of the [evidence report](#7-gather-evidence). Optional: a sample without one is compared unmasked and listed in `missing_samples.csv`. |

**`validation_key.csv`**

```csv
sample,component,analyses
AR1101,accuracy,all
AR1102,both,clade;snps
AR1103,precision,fks1
```

| Column | Values |
|---|---|
| `sample` | the sample's base name, as MycoSNP reports it |
| `component` | `accuracy`, `precision` or `both` |
| `analyses` | any of `clade`, `fks1`, `snps` separated by `;`, or `all` (blank means all) |

Rows for the same sample are combined, so its analyses can differ between accuracy and precision.

### CorgiSNPs run (`--corgi`)

The output directory of one run. These files are found anywhere inside it:

| File | What is read | What it is used for |
|---|---|---|
| `*CorgiSNPs-summary.csv` | `sample`, `qc_status`, `qc_reason` | Which results exist for each sample, and which pass QC. |
| | `subtype` | The CorgiSNPs clade. |
| | `amr_variants_target` | The CorgiSNPs FKS1 mutations; only entries for FKS1 HS1, HS2 and HS3 are used. |
| `*_full.csv[.gz]` | `CHROM`, `POS`, `FILTER`, the reference column and one column per sample | The CorgiSNPs base at every genome position, one file per clade reference. All SNP counts come from this file. |
| `*tagged*.vcf.gz` | the record at each SNP difference | The CorgiSNPs side of the [evidence report](#7-gather-evidence) only. It does not affect any agreement figure. |

## How the comparison is made

### 1. Link samples

A CorgiSNPs or MycoSNP name belongs to a key sample when it equals the key name, or starts or ends
with it next to `-`, `_` or `.`: `AR1101-WA-SH1347-260918` belongs to `AR1101`. If several key names
fit, the longest is used. CorgiSNPs results that belong to the same key sample are its replicates.

### 2. Apply QC and choose what to compare

- **Accuracy** compares one CorgiSNPs result per sample to MycoSNP. Results that fail QC are set
  aside, then the first remaining name in natural order is used (`-rep2` before `-rep10`). The choice
  never depends on the results. A sample with no passing result is excluded.
- **Precision** compares every pair of replicates, so *n* replicates give *n*(*n* − 1)/2 pairs. A pair
  is excluded if either replicate fails QC.

### 3. Compare clade and FKS1

**Clade.** Both values are reduced to `Clade <roman numeral>` (`cladeII-GCF_003013715.1…` and
`clade 2` both become `Clade II`) and must be equal.

**FKS1.** Each result becomes a set of protein changes, such as `{p.Ser639Phe}`, and the two sets must
be identical. One extra or missing mutation is a disagreement; two empty sets agree. Synonymous
MycoSNP changes are removed first, because CorgiSNPs reports only moderate and high impact changes.

| Missing value | Result |
|---|---|
| Accuracy: MycoSNP has no value | not evaluable (left out of the denominator) |
| Accuracy: MycoSNP has a value, CorgiSNPs does not | disagreement |
| Precision: neither replicate has a value | not evaluable |
| Precision: only one replicate has a value | disagreement |

### 4. Convert MycoSNP calls to one base per position

Each clade's `finalfiltered.vcf.gz` is expanded to the layout of CorgiSNPs' `full.csv`: one row for
every position of the reference, one column per sample. This uses the unchanged upstream converter in
`bin/mycosnp_corgisnps_snpdists/`. A sample's base is:

| In the VCF | Base written |
|---|---|
| No record at the position | reference base |
| Record not passing `FILTER` | `N` |
| Reference genotype | reference base |
| SNP with `DP` ≥ `--min_depth` | alternate base |
| SNP with `DP` < `--min_depth` | `N` |
| Missing or heterozygous genotype | `N` |
| Insertion or deletion | `N` at the record's position |

The row's `FILTER` is then set, using the first that applies:

- `above_max_amb_samples`: more samples are `N` than 10% of the samples in the VCF (rounded down, at
  least 1)
- `ambiguous_reference`: the reference base is `N`
- `constant`: no SNP was found at the position

### 5. Mask positions MycoSNP could not call

The VCF lists only positions that vary in some sample, so step 4 writes the reference base everywhere
else, even where MycoSNP had no reads. Each accuracy sample's gVCF, which covers the whole genome, is
used to correct this. A MycoSNP base is treated as `N` when:

- no gVCF record covers the position
- the genotype is missing
- depth is below `--min_depth`: `MIN_DP` for reference blocks, `DP` for variant records
- `GQ` is below `--gvcf_min_gq`
- the position lies inside a called deletion

Only MycoSNP calls are masked, so precision is not affected.

### 6. Compare SNPs

A `full.csv` is assigned to the clade whose reference contains its contigs. Samples are compared only
when both sides use the same reference; otherwise the sample is reported as `reference_mismatch` and
not counted.

Every reference position is put into one category, checked in this order:

| Check | Counted as |
|---|---|
| 1. Either file has `ambiguous_reference` | `positions_excluded_ambiguous_reference` |
| 2. MycoSNP row has `above_max_amb_samples`, or a CorgiSNPs row has `below_min_cf` | `positions_skipped_N` |
| 3. Position is masked (accuracy only) | `positions_skipped_N`, and `positions_masked_by_gvcf` |
| 4. Either base is `N`, `.` or blank | `positions_skipped_N` |
| 5. Anything else | `positions_compared` |

When both rows are `constant`, check 4 is skipped: neither pipeline found a SNP there, so the position is
counted as compared and matching. This includes the position of an insertion or deletion, which
[the conversion](#4-convert-mycosnp-calls-to-one-base-per-position) writes as `N`.

The compared positions are then split by whether each base is an alternate (differs from the
reference):

| First (MycoSNP or replicate A) | Second (CorgiSNPs or replicate B) | Counted as |
|---|---|---|
| reference | reference | agreement |
| alternate | same alternate | `concordant_alt` |
| alternate | reference | `mycosnp_alt_only` or `a_alt_only` |
| reference | alternate | `corgisnps_alt_only` or `b_alt_only` |
| alternate | different alternate | `different_alt_alleles` |

```
total_differences  = first alt only + second alt only + different_alt_alleles
alt_sites_compared = concordant_alt + total_differences
agrees on SNPs     = total_differences < --snp_diff_threshold
```

In the result tables these columns start with `snp_`.

### 7. Gather evidence

For each accuracy SNP difference, the gVCF and tagged VCF records at that position are written side by
side. A variant record starting at the position is preferred, then a reference block, then any other
record that spans it. Each pipeline's record gets one assessment:

| Assessment | Meaning |
|---|---|
| `supports_mycosnp`, `supports_corgisnps`, `supports_both`, `supports_neither` | the call or calls that the record's genotype matches |
| `low_confidence_ref`, `low_confidence_alt` | `GQ` is below `--evidence_min_gq` |
| `no_coverage`, `no_genotype`, `ambiguous_genotype` | no reads, no genotype, or a heterozygous or unclear one |
| `within_deletion`, `within_called_deletion` | the base is deleted |
| `not_covered_by_gvcf` | the gVCF has no record there |

`_by_absence` is added when the CorgiSNPs VCF has no record there, which is read as a reference call.
`_spanning_record` is added when the record only spans the position. This step explains differences; it
does not change any count.

## Metrics

Each row of `validation_summary.csv` is one metric:

```
percent_agreement = 100 × agreements / comparisons
```

| Metric | Agreements | Comparisons |
|---|---|---|
| `clade` | same clade | samples or pairs with an evaluable clade |
| `fks1_hotspot` | identical mutation sets | samples or pairs with an evaluable FKS1 result |
| `snps` | fewer than `--snp_diff_threshold` differences | samples or pairs whose SNPs were compared |
| `snp_positions` | `positions_compared` − `total_differences` | `positions_compared` |
| `snp_alt_sites` | `concordant_alt` | `alt_sites_compared` |
| `samples_evaluated` (accuracy) | samples compared | accuracy samples in the key |
| `qc_status` (precision) | same QC outcome | all replicate pairs, including those failing QC |

`snp_positions` and `snp_alt_sites` add up the counts of all samples or pairs before dividing. When
more than one clade was compared, the three SNP metrics are repeated for each, e.g. `snps [Clade I]`.

`snp_positions` is always close to 100% because almost every position matches the reference.
`snp_alt_sites` looks only at positions where at least one side has a SNP, so it is the stricter
measure. For example, a sample with 12,000,000 positions compared, 497 matching SNPs and 3
differences gives:

```
snp_positions = 100 × (12,000,000 − 3) / 12,000,000 = 99.99998%   (reported as 100.0000)
snp_alt_sites = 100 × 497 / (497 + 3)               = 99.4%
snps          : 3 < 10, so the sample agrees
```

The `samples` column is the number of different samples compared. `not_evaluable` counts samples or
pairs that passed QC but could not be compared for that metric.

## Outputs

| File | Contents |
|---|---|
| `validation_summary.csv` | the metrics above |
| `accuracy_results.csv` | one row per accuracy sample: the replicate used, clade, FKS1 and SNP results |
| `precision_results.csv` | one row per replicate pair |
| `snp_differences.csv` | every SNP difference, accuracy and precision |
| `snp_disagreement_evidence.csv` | evidence from both pipelines at each accuracy SNP difference |
| `snp_disagreement_summary.csv` | assessments counted per sample |
| `missing_samples.csv` | samples or analyses that were not compared, and why |
| `qc_failures.csv` | CorgiSNPs results failing QC |

## Files

| File | Purpose |
|---|---|
| `main.nf`, `modules/`, `nextflow.config` | the workflow, its processes and default options |
| `bin/validation_steps.py`, `bin/corgisnps_validation/` | the calculations described above |
| `bin/mycosnp_corgisnps_snpdists/` | upstream MycoSNP converter and comparison rules, unchanged |
| `myco_variants.csv` | default clade references |
| `Dockerfile`, `environment.yml` | the software needed: Python 3.11 and scipy 1.11 (scipy 1.12 removed a function `vcfTools.py` uses) |
