#!/usr/bin/env nextflow
//
// Validate one CorgiSNPs run against MycoSNP (accuracy) and against itself (precision). See README.md.
//

include { locateTruth; locateRun } from './modules/locate_inputs'
include { isOn                   } from './modules/processes'
include { PLAN_COMPARISONS       } from './modules/processes'
include { CONVERT_MYCOSNP        } from './modules/processes'
include { MASK_GVCF              } from './modules/processes'
include { COMPARE_SNPS           } from './modules/processes'
include { COLLECT_EVIDENCE       } from './modules/processes'
include { REPORT                 } from './modules/processes'

def helpMessage() {
    return """
    Validate one CorgiSNPs run against MycoSNP (accuracy) and against itself (precision).

    Usage:
      nextflow -C ${projectDir}/nextflow.config run ${projectDir} -profile docker \\
          --truth <TRUTH> --corgi <RUN> --outdir <OUTDIR> [options] [-resume]

    Required:
      --truth               MycoSNP truth dataset, local directory or s3://
      --corgi               CorgiSNPs output directory of the run to validate, local or s3://
      --outdir              Where the results are written

    Options (default):
      --qc_pass_values      qc_status values that pass, comma-separated (PASS)
      --include_qc_fail     Keep CorgiSNPs samples failing QC (false)
      --sample_regex        Regex with (?P<sample>...) to extract base sample names
      --keep_synonymous     Keep synonymous MycoSNP FKS1 changes (false)
      --skip_snps           Skip genome-wide SNP comparisons (false)
      --min_depth           Min. depth for MycoSNP calls (10)
      --snp_diff_threshold  A sample or pair agrees with fewer alt-allele differences than this (10)
      --gvcf_mask           Treat positions a MycoSNP gVCF could not call as N (true)
      --gvcf_min_gq         gVCF records with GQ below this are masked (1)
      --gvcf_block_depth    Depth of gVCF reference blocks: min or median (min)
      --evidence_min_gq     Evidence report: GQ below this is low confidence (20)
      --container           Container image
      --publish_dir_mode    How results are copied to --outdir (copy)
      --log_level           DEBUG, INFO, WARNING or ERROR (INFO)
    """.stripIndent()
}

def plainName(String name) {
    return name.replaceAll('[-_]', '').toLowerCase()
}

// Stop on missing, misspelled or malformed options rather than validating with the wrong settings
def checkParams() {
    def flags    = ['include_qc_fail', 'keep_synonymous', 'skip_snps', 'gvcf_mask', 'help']
    def integers = ['min_depth', 'snp_diff_threshold', 'gvcf_min_gq', 'evidence_min_gq']
    def choices  = [
        gvcf_block_depth: ['min', 'median'],
        log_level       : ['DEBUG', 'INFO', 'WARNING', 'ERROR']
    ]
    def required = ['truth', 'corgi', 'outdir']
    def known    = flags + integers + required + choices.keySet() + ['qc_pass_values', 'sample_regex', 'container', 'publish_dir_mode']

    def problems = []
    // Nextflow may also store --some-option as someOption; report each option once
    params.keySet().findAll { name -> !(name in known) }.unique { name -> plainName(name) }.each { name ->
        def suggestion = known.find { other -> plainName(other) == plainName(name) }
        problems << "unknown option --${name}${suggestion ? " (use --${suggestion})" : ''}"
    }
    required.each { name ->
        if (!params[name] || params[name] == true) {
            problems << "--${name} is required"
        }
    }
    flags.each { name ->
        if (!(params[name].toString() in ['true', 'false'])) {
            problems << "--${name} must be true or false, not '${params[name]}'"
        }
    }
    integers.each { name ->
        if (!(params[name].toString() ==~ /\d+/)) {
            problems << "--${name} must be a whole number, not '${params[name]}'"
        }
    }
    choices.each { name, values ->
        if (!(params[name] in values)) {
            problems << "--${name} must be one of ${values.join(', ')}, not '${params[name]}'"
        }
    }
    if (params.sample_regex && !params.sample_regex.toString().contains('(?P<sample>')) {
        problems << '--sample_regex must contain a named group (?P<sample>...)'
    }
    if (problems) {
        error("Invalid options:\n  ${problems.join('\n  ')}\nUse --help for the list of options.")
    }
}

// Checksum of the scripts every task uses
def scriptsChecksum() {
    def scripts = files("${projectDir}/bin/**.py").sort { path -> path.toString() }
    return scripts.collect { path -> path.text }.join('\n').md5()
}

def locationsOf(List paths) {
    return paths.collect { path -> path.toUriString() }
}

workflow {
    main:
    if (isOn(params.help)) {
        log.info(helpMessage())
        exit(0)
    }
    // The pipeline's own nextflow.config is also read when it is in the launch directory, and breaks this one
    if (workflow.manifest.name != 'NW-PaGe/CorgiSNPs-validation') {
        error("Another nextflow.config is in use. Run with: nextflow -C ${projectDir}/nextflow.config run ${projectDir} ...")
    }
    checkParams()

    // =========================================================================
    // Inputs
    // =========================================================================
    def truth     = locateTruth(params.truth.toString(), file("${projectDir}/myco_variants.csv"))
    def run       = locateRun(params.corgi.toString())
    def code      = scriptsChecksum()
    def summaries = groovy.json.JsonOutput.toJson([summaries: locationsOf(run.summaries)])
    def locations = groovy.json.JsonOutput.toJson([
        summaries : locationsOf(run.summaries),
        full_csvs : locationsOf(run.full_csvs),
        clades    : truth.clades.collect { clade -> clade.clade },
        gvcfs     : locationsOf(truth.gvcfs),
        corgi_vcfs: locationsOf(run.corgi_vcfs)
    ])
    truth.clades.each { clade ->
        log.info("${clade.clade}: ${clade.vcf.toUriString()} (reference ${clade.reference.name}, ${clade.gvcfs.size()} gVCFs)")
    }
    log.info("CorgiSNPs run: ${run.summaries.size()} summary, ${run.full_csvs.size()} full.csv and ${run.corgi_vcfs.size()} VCF file(s)")

    // =========================================================================
    // Plan: which samples and files are compared
    // =========================================================================
    PLAN_COMPARISONS(
        truth.key,
        truth.myco_summary,
        truth.myco_fks1,
        run.summaries,
        run.full_csvs,
        truth.clades.collect { clade -> clade.vcf },
        truth.clades.collect { clade -> clade.reference },
        truth.gvcfs,
        run.corgi_vcfs,
        locations,
        code
    )

    // One item per group of comparisons that read the same files
    ch_groups = PLAN_COMPARISONS.out.plan
        .flatMap { plan -> new groovy.json.JsonSlurperClassic().parseText(plan.text).groups }
        .branch { group ->
            accuracy : group.component == 'accuracy'
            precision: true
        }

    // =========================================================================
    // MycoSNP calls: convert each clade's VCF, and mask what the gVCFs could not call
    // =========================================================================
    CONVERT_MYCOSNP(
        ch_groups.accuracy
            .map { group -> group.clade_index }
            .unique()
            .map { index -> [truth.clades[index].clade, truth.clades[index].vcf, truth.clades[index].reference] },
        code
    )

    ch_mask_jobs = ch_groups.accuracy.flatMap { group ->
        def jobs = group.comparisons.findAll { item -> item.mask?.gvcf != null }
        jobs.collect { item -> [item.sample, group.id, jobs.size(), [item.col_a, item.sample].unique(), truth.gvcfs[item.mask.gvcf]] }
    }
    MASK_GVCF(
        ch_mask_jobs.map { sample, _id, _n, names, gvcf -> [sample, names, gvcf] },
        code
    )

    // [group id, [masks]]; groups without masks get an empty list
    ch_masks = ch_mask_jobs
        .map { sample, id, n, _names, _gvcf -> [sample, id, n] }
        .join(MASK_GVCF.out.mask)
        .map { sample, id, n, mask -> [groupKey(id, n), sample, mask] }
        .groupTuple()
        .map { id, samples, masks -> [id.toString(), [samples, masks].transpose().sort { pair -> pair[0] }.collect { pair -> pair[1] }] }
        .mix(
            ch_groups.accuracy
                .filter { group -> !group.comparisons.any { item -> item.mask?.gvcf != null } }
                .map { group -> [group.id, []] }
        )

    // =========================================================================
    // Compare
    // =========================================================================
    ch_accuracy = ch_groups.accuracy
        .map { group -> [truth.clades[group.clade_index].clade, group] }
        .combine(CONVERT_MYCOSNP.out.converted, by: 0)
        .map { _clade, group, converted, status -> [group.id, groovy.json.JsonOutput.toJson(group), converted, status, run.full_csvs[group.full_b]] }
        .join(ch_masks)

    ch_precision = ch_groups.precision.map { group ->
        def file_a = group.full_a == group.full_b ? [] : run.full_csvs[group.full_a]
        [group.id, groovy.json.JsonOutput.toJson(group), file_a, [], run.full_csvs[group.full_b], []]
    }

    COMPARE_SNPS(ch_accuracy.mix(ch_precision), code)

    // =========================================================================
    // Read evidence for each accuracy difference
    // =========================================================================
    COLLECT_EVIDENCE(
        COMPARE_SNPS.out.result.join(
            ch_groups.accuracy.map { group ->
                [
                    group.id,
                    groovy.json.JsonOutput.toJson(group),
                    group.gvcfs.collect { index -> truth.gvcfs[index] },
                    group.corgi_vcfs.collect { index -> run.corgi_vcfs[index] }
                ]
            }
        ),
        truth.key,
        code
    )

    // =========================================================================
    // Report
    // =========================================================================
    REPORT(
        PLAN_COMPARISONS.out.plan,
        truth.key,
        truth.myco_summary,
        truth.myco_fks1,
        run.summaries,
        COMPARE_SNPS.out.result.map { _id, result -> result }.toSortedList { a, b -> a.name <=> b.name },
        COMPARE_SNPS.out.differences.toSortedList { a, b -> a.name <=> b.name },
        COLLECT_EVIDENCE.out.evidence.toSortedList { a, b -> a.name <=> b.name },
        summaries,
        code
    )
    REPORT.out.summary.view { text -> "${text}\nResults: ${params.outdir}" }
}
