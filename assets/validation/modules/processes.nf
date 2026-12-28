//
// Each process runs one command of bin/validation_steps.py.
//
// Nextflow already escapes file names in scripts; quote() is for option values.
// Lists of files are staged as <directory>/1/<name>, <directory>/2/<name>, ... because names repeat.
// `code` is a checksum of bin/: Nextflow does not notice changes to imported modules, so it is part of
// every task to make -resume rerun the work when the scripts change.
//

def quote(value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

// A true/false option: newer Nextflow versions pass command line values as text ('false')
def isOn(value) {
    return value.toString() == 'true'
}

// Options shared by the steps that read the sample key and the summary tables
def tableOptions() {
    return [
        "--qc-pass-values ${quote(params.qc_pass_values)}",
        isOn(params.include_qc_fail) ? '--include-qc-fail' : '',
        isOn(params.keep_synonymous) ? '--keep-synonymous' : '',
        regexOption()
    ].findAll().join(' ')
}

def regexOption() {
    return params.sample_regex ? "--sample-regex ${quote(params.sample_regex)}" : ''
}

// Link samples, apply QC, choose replicates and decide which files are compared
process PLAN_COMPARISONS {
    input:
    path key          , stageAs: 'key/*'
    path myco_summary , stageAs: 'mycosnp_summary/*'
    path myco_fks1    , stageAs: 'mycosnp_fks1/*'
    path summaries    , stageAs: 'summaries/?/*'
    path full_csvs    , stageAs: 'full_csvs/?/*'
    path clade_vcfs   , stageAs: 'clade_vcfs/?/*'
    path clade_refs   , stageAs: 'clade_references/?/*'
    path gvcfs        , stageAs: 'gvcfs/?/*'
    path corgi_vcfs   , stageAs: 'corgi_vcfs/?/*'
    val  locations
    val  code

    output:
    path 'plan.json', emit: plan

    script:
    def options = [
        tableOptions(),
        isOn(params.skip_snps) ? '--skip-snps' : '',
        isOn(params.gvcf_mask) ? '--gvcf-mask' : ''
    ].findAll().join(' ')
    """
    # scripts: ${code}
    cat > locations.json << 'END_LOCATIONS'
    ${locations}
    END_LOCATIONS

    validation_steps.py --log-level ${params.log_level} plan \\
        --key ${key} \\
        --myco-summary ${myco_summary} \\
        --myco-fks1 ${myco_fks1} \\
        --locations locations.json \\
        ${options}
    """
}

// Convert a clade's MycoSNP VCF to the per-position table that CorgiSNPs writes (full.csv)
process CONVERT_MYCOSNP {
    tag "${clade}"

    input:
    tuple val(clade), path(vcf, stageAs: 'vcf/*'), path(reference, stageAs: 'reference/*')
    val code

    output:
    tuple val(clade), path('mycosnp_full.csv'), path('convert.json'), emit: converted

    script:
    """
    # scripts: ${code}
    validation_steps.py --log-level ${params.log_level} convert \\
        --clade ${quote(clade)} \\
        --vcf ${vcf} \\
        --reference ${reference} \\
        --min-depth ${params.min_depth}
    """
}

// Find the positions where a sample's MycoSNP gVCF has too little evidence for a call
process MASK_GVCF {
    tag "${sample}"

    input:
    tuple val(sample), val(names), path(gvcf, stageAs: 'gvcf/*')
    val code

    output:
    tuple val(sample), path('mask.json'), emit: mask

    script:
    """
    # scripts: ${code}
    validation_steps.py --log-level ${params.log_level} mask \\
        --sample ${quote(sample)} \\
        --names ${names.collect { name -> quote(name) }.join(' ')} \\
        --gvcf ${gvcf} \\
        --min-depth ${params.min_depth} \\
        --gvcf-min-gq ${params.gvcf_min_gq} \\
        --gvcf-block-depth ${params.gvcf_block_depth}
    """
}

// Compare samples genome-wide: MycoSNP vs CorgiSNPs (accuracy) or CorgiSNPs replicates (precision)
process COMPARE_SNPS {
    tag "${id}"

    input:
    // file_a is empty when both sides are in file_b; convert_status is empty for precision
    tuple val(id), val(group), path(file_a, stageAs: 'a/*'), path(convert_status), path(file_b, stageAs: 'b/*'), path(masks, stageAs: 'masks/?/*')
    val code

    output:
    tuple val(id), path("${id}.result.json"), emit: result
    path "${id}.differences.csv"            , emit: differences

    script:
    """
    # scripts: ${code}
    cat > group.json << 'END_GROUP'
    ${group}
    END_GROUP

    validation_steps.py --log-level ${params.log_level} compare \\
        --group group.json \\
        --file-a ${file_a ?: file_b} \\
        --file-b ${file_b} ${convert_status ? "--convert-status ${convert_status}" : ''}
    """
}

// Look up each accuracy SNP difference in the MycoSNP gVCF and the CorgiSNPs VCF
process COLLECT_EVIDENCE {
    tag "${id}"

    input:
    tuple val(id), path(result), val(group), path(gvcfs, stageAs: 'gvcfs/?/*'), path(corgi_vcfs, stageAs: 'corgi_vcfs/?/*')
    path key, stageAs: 'key/*'
    val  code

    output:
    path "${id}.evidence.json", emit: evidence

    script:
    """
    # scripts: ${code}
    cat > group.json << 'END_GROUP'
    ${group}
    END_GROUP

    validation_steps.py --log-level ${params.log_level} evidence \\
        --group group.json \\
        --result ${result} \\
        --key ${key} \\
        --evidence-min-gq ${params.evidence_min_gq} ${regexOption()}
    """
}

// Write the result tables
process REPORT {
    publishDir "${params.outdir}", mode: params.publish_dir_mode, pattern: 'results/*.csv', saveAs: { name -> name.tokenize('/')[-1] }

    input:
    path plan
    path key          , stageAs: 'key/*'
    path myco_summary , stageAs: 'mycosnp_summary/*'
    path myco_fks1    , stageAs: 'mycosnp_fks1/*'
    path summaries    , stageAs: 'summaries/?/*'
    path snp_results  , stageAs: 'snp_results/?/*'
    path differences  , stageAs: 'differences/?/*'
    path evidence     , stageAs: 'evidence/?/*'
    val  locations
    val  code

    output:
    path 'results/*.csv', emit: tables
    stdout                emit: summary

    script:
    """
    # scripts: ${code}
    cat > locations.json << 'END_LOCATIONS'
    ${locations}
    END_LOCATIONS

    validation_steps.py --log-level ${params.log_level} report \\
        --plan ${plan} \\
        --key ${key} \\
        --myco-summary ${myco_summary} \\
        --myco-fks1 ${myco_fks1} \\
        --locations locations.json \\
        --snp-diff-threshold ${params.snp_diff_threshold} \\
        --outdir results \\
        ${tableOptions()}
    """
}
