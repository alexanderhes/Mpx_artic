#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Import workflows
include { ARTIC }               from './workflows/artic'
include { CONSENSUS }           from './workflows/consensus'
include { VERSION_SCHEME }      from './modules/versions'
include { VERSION_ARTIC }       from './modules/versions'
include { VERSION_NEXTCLADE }   from './modules/versions'
include { VERSION_USHER }       from './modules/versions'
include { VERSION_GOFASTA }     from './modules/versions'
include { VERSION_BEDTOOLS }    from './modules/versions'
include { VERSION_R }           from './modules/versions'
include { VERSION_R_APE }       from './modules/versions'
include { COLLECT_VERSIONS }    from './modules/versions'


// Define parameters
params.input_dir = "$projectDir/samplesheet_mpox_test.csv"
params.fasta     = null

// Define the main workflow
workflow {
    // -------------------------------------------------------------------------
    // Fail fast on an unknown clade: a typo must not silently fall through to
    // the clade II assets and produce a confidently wrong phylogenetic placement.
    // -------------------------------------------------------------------------
    if (!(params.clade in ['auto', 'I', 'II'])) {
        error "params.clade must be 'auto', 'I' or 'II', got '${params.clade}'. " +
              "'auto' decides per sample from the reads; 'I' uses NC_003310.1 " +
              "assets and 'II' uses NC_063383 for every sample."
    }
    if (!(params.clade_default in ['I', 'II'])) {
        error "params.clade_default must be 'I' or 'II', got '${params.clade_default}'."
    }
    // Under 'auto' the per-sample clade comes from CLADE_CHECK, so turning the
    // check off would leave nothing to decide with.
    if (params.clade == 'auto' && !params.clade_check) {
        error "params.clade = 'auto' needs clade_check = true: the clade is read " +
              "from the competitive mapping. Set --clade I or --clade II to force " +
              "one clade without the check."
    }
    if (params.clade == 'auto' && params.fasta) {
        error "params.clade = 'auto' is not available in consensus mode (--fasta): " +
              "the clade is decided from reads, and consensus mode has none. " +
              "Set --clade I or --clade II."
    }
    if (!(params.prep in ['native', 'rapid'])) {
        error "params.prep must be 'native' (ligation/SQK-NBD) or 'rapid' " +
              "(transposase/SQK-RBK), got '${params.prep}'."
    }
    log.info "Prep ${params.prep}: guppyplex --min-length ${params.min_length}" +
             ((params.max_length as int) > 0 ? " --max-length ${params.max_length}" : " (no upper bound)")
    if (params.clade == 'auto') {
        log.info "Clade auto: each sample's reference, scheme and tree follow its " +
                 "own competitive mapping (${params.clade_check_reads} reads). " +
                 "A sample matching neither clade falls back to clade " +
                 "${params.clade_default} with a warning."
    }
    else {
        log.info "Clade ${params.clade} (forced): ref=${file(params.ref_file).name}, " +
                 "bed=${file(params.bed_file).name}, " +
                 "usher_ref=${file(params.usher_ref).name}, " +
                 "usher_mask=${file(params.usher_mask).name}, " +
                 "tree=${params.usher_tree_prefix}"
    }

    // --fasta switches to consensus mode (finished genomes, no ARTIC)
    if (params.fasta) {
        CONSENSUS()
        run_name_ch = CONSENSUS.out.run_name
    } else {
        ARTIC()
        run_name_ch = ARTIC.out.run_name
    }

    // -------------------------------------------------------------------------
    // Capture tool versions for retrospective auditability
    // -------------------------------------------------------------------------
    def scheme_assets = { c ->
        params.clade == 'auto' || params.clade == c
            ? params.clade_assets[c].subMap('bed_file', 'ref_file', 'usher_ref', 'usher_mask')
                                    .values().collect { file(it) }
            : []
    }
    VERSION_SCHEME(scheme_assets('I'), scheme_assets('II'))
    VERSION_ARTIC()
    VERSION_NEXTCLADE()
    VERSION_USHER()
    VERSION_GOFASTA()
    VERSION_BEDTOOLS()
    VERSION_R()
    VERSION_R_APE()

    all_versions = VERSION_SCHEME.out
        .mix(
            VERSION_ARTIC.out,
            VERSION_NEXTCLADE.out,
            VERSION_USHER.out,
            VERSION_GOFASTA.out,
            VERSION_BEDTOOLS.out,
            VERSION_R.out,
            VERSION_R_APE.out
        )
        .collect()

    COLLECT_VERSIONS(run_name_ch, all_versions)
}
