//
// Find every input inside the truth dataset and the CorgiSNPs run (each a local directory or s3://).
// Layouts: see README.md.
//

// Every file under a directory: [path relative to it: file], sorted by path
def listFiles(String root) {
    def prefix  = file(root.replaceAll('/+$', ''), checkIfExists: true).toUriString().replaceAll('/+$', '') + '/'
    def listing = files("${prefix}**", type: 'file')
        .collectEntries { path -> [(path.toUriString().substring(prefix.length())): path] }
        .sort()
    if (!listing) {
        error("No files under ${root}")
    }
    return listing
}

def matching(Map listing, String regex) {
    return listing.findAll { name, _path -> name ==~ regex }.values().toList()
}

def exactlyOne(List found, String what, String root) {
    if (found.size() != 1) {
        def names = found.collect { path -> path.toUriString() }.join(', ')
        error("Expected one ${what} under ${root}, found ${found.size()}${names ? ': ' + names : ''}")
    }
    return found[0]
}

def locateTruth(String root, defaultReferences) {
    def listing = listFiles(root)
    def clade_references = (listing['myco_variants.csv'] ?: defaultReferences)
        .splitCsv(header: true, strip: true)
        .findAll { row -> row.clade }

    // A clade's directory is the one holding its reference
    def clades = clade_references.collect { row ->
        if (!row.reference) {
            error("myco_variants.csv has no reference for ${row.clade}")
        }
        def name      = row.reference.tokenize('/')[-1]
        def quoted    = java.util.regex.Pattern.quote(name)
        def reference = exactlyOne(matching(listing, "clade-specific/.+/${quoted}(\\.gz)?"), "${row.clade} reference (${name})", root)
        def directory = java.util.regex.Pattern.quote(listing.find { _name, path -> path == reference }.key.replaceAll('/[^/]+$', ''))
        def vcfs      = matching(listing, "${directory}/.*combined/finalfiltered/.*\\.vcf\\.gz")
        def preferred = vcfs.findAll { path -> path.name == 'finalfiltered.vcf.gz' }
        [
            clade    : row.clade,
            reference: reference,
            vcf      : exactlyOne(preferred ?: vcfs, "${row.clade} finalfiltered VCF", root),
            gvcfs    : matching(listing, "${directory}/.*haplotypecaller/.*\\.g\\.vcf\\.gz")
        ]
    }
    if (!clades) {
        error("myco_variants.csv lists no clades")
    }
    return [
        key         : exactlyOne(matching(listing, 'validation_key\\.csv'), 'validation_key.csv', root),
        myco_summary: exactlyOne(matching(listing, 'pre-mycosnp/.*pre-mycosnp-summary\\.csv'), 'pre-mycosnp/*pre-mycosnp-summary.csv', root),
        myco_fks1   : exactlyOne(matching(listing, 'fks1/.*_fks1\\.csv'), 'fks1/*_fks1.csv', root),
        clades      : clades,
        gvcfs       : clades.collectMany { clade -> clade.gvcfs }.unique()
    ]
}

def locateRun(String root) {
    def listing   = listFiles(root)
    def summaries = matching(listing, '.*CorgiSNPs-summary\\.csv')
    if (!summaries) {
        error("No *CorgiSNPs-summary.csv under ${root}")
    }
    if (summaries.size() > 1) {
        log.warn("${summaries.size()} CorgiSNPs summaries under ${root}; using all: ${summaries.collect { path -> path.toUriString() }.join(', ')}")
    }
    // One file per table: the plain one if both plain and gzipped exist
    def full_csvs = listing
        .findAll { name, _path -> name ==~ '.*_full\\.csv(\\.gz)?' && !(name.endsWith('.gz') && listing.containsKey(name.replaceAll('\\.gz$', ''))) }
        .values().toList()
    if (!full_csvs) {
        log.warn("No CorgiSNPs full.csv files under ${root}; SNP comparisons will not run")
    }
    return [
        summaries : summaries,
        full_csvs : full_csvs,
        corgi_vcfs: matching(listing, '.*tagged.*\\.vcf\\.gz')
    ]
}
