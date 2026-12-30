# NW-PaGe/corgisnps: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [date]

Initial release of NW-PaGe/corgisnps, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Variant calling and phylogenetic parameters can be set per species or per subtype in the species manifest. Precedence is subtype > species > run-level parameter; overrides are validated on load and listed in the log.
- Automated QC checks de novo assembly length and GC content against a min / max range per species instead of a z-score. Ranges can be set per species in the reference manifest (`length_range`, `gc_range`) and are otherwise taken from the NCBI statistics (`make_ncbi_stats.py` now pre-computes them). Summary columns `denovo_length_range`, `denovo_gc_range` and `qc_range_source` replace `denovo_length_z` and `denovo_gc_z`.
- Species aliases in the reference manifest are used to find a species in the NCBI statistics (e.g. a samplesheet species of `Candida auris`).

### `Changed`

- `--reference_db` has been renamed to `--species_config`, and its bundled directory has moved from `assets/reference_db/` to `assets/species_config/`. Runs that still set `reference_db` stop with an error.
- The minimum Nextflow version is now 26.04.0, as required by nf-schema 2.8.0. The deprecated `manifest.defaultBranch` has been removed.
- The maximum read position bias score (`max_read_pos_bias`, freebayes `RPP`) is now 40 instead of 30, both as the run-level default and for _C. auris_ in the reference manifest.
- The validation in `assets/validation` is now a Nextflow pipeline. It replaces `run_validation.sh`; options are written with underscores (e.g. `--min_depth`), and `-resume` replaces the cache in the truth dataset.

### `Fixed`

- Runs that fail before MultiQC no longer hang when `--email` or `--email_on_fail` is set.
- The `conda` environment files for `FILTER_VCF` and `GAMBIT_QUERY` now exist, and the undefined `params.enable_conda` is no longer used. The `conda` profile is still incomplete, because other local modules have no conda environment.
- The `ncbi_stats` default in `nextflow_schema.json` matches the file in `assets/ncbi_stats`.
- CI installs the Nextflow version named in the test matrix, tests the minimum supported version, and no longer runs the `conda` profile. The default nf-test sets `--db` and reads the correct versions file.
- _C. auris_ FKS1 HS3 in the reference manifest now covers codons 686-696 (221790-221822), the equivalent of _S. cerevisiae_ Fks1 hot spot 3, instead of codon 691 only (221805-221807, the MycoSNP/snpeffr default). Changes such as L686F and M690I/V are now reported in HS3.
- A failed Shovill assembly no longer stops the run or drops the sample. The failure is ignored (after one retry on resource-related exits), and the sample is reported as unclassified with the reason `Shovill de novo assembly failed`, so it still gets a summary line (QC `FAIL`) and is kept out of VARIANTS / AMR / PHYLO.

### `Dependencies`

### `Deprecated`

- `--max_z_score_qc` has been removed; assembly QC now uses the species' length and GC ranges.
