// -------------------------------------------------------------------------
// Consensus mode: finished genomes (one FASTA per sample, file name = PrøveID)
// -> Nextclade typing and UShER placement in the global tree
// -------------------------------------------------------------------------

include { PREPARE_CONSENSUS }   from '../modules/prepare_consensus'
include { NEXTCLADE }           from '../modules/nextclade'
include { CONSENSUS_SUMMARY }   from '../modules/consensus_summary'
include { USHER_PLACEMENT }     from '../subworkflows/usher_placement'

workflow CONSENSUS {
    main:
    def samplesheet = file(params.input_dir, checkIfExists: true)

    // Run name comes from the samplesheet and must be a single value
    def run_names = samplesheet
        .splitCsv(header: true, sep: ';')
        .collect { row -> row.find { k, v -> k.replace('﻿', '').trim() == 'RunName' }?.value?.trim() }
        .unique()
    if (run_names.size() != 1 || !run_names[0]) {
        error "Consensus mode: samplesheet must have a RunName column with exactly one value, found: ${run_names}"
    }
    def run = run_names[0]

    // Consensus mode cannot infer the clade: there are no reads to map, so
    // main.nf requires an explicit --clade here. Every genome in the run is
    // placed in that clade's tree.
    def clade = params.clade
    def assets = params.clade_assets[clade]

    fasta_files = channel
        .fromPath(params.fasta, checkIfExists: true)
        .collect()
        .map { files -> tuple(run, files) }

    // Validate inputs, rename headers to sample IDs and orient to the reference
    PREPARE_CONSENSUS(fasta_files, samplesheet, file(assets.usher_ref))

    prepared_samplesheet = PREPARE_CONSENSUS.out.samplesheet

    // Clade/lineage assignment
    NEXTCLADE(PREPARE_CONSENSUS.out.combined_fasta)

    // UShER phylogenetic placement and closest-neighbor report
    USHER_PLACEMENT(PREPARE_CONSENSUS.out.combined_fasta, prepared_samplesheet, clade)

    // The report carries its clade; the summary only needs the table.
    neighbor_report = USHER_PLACEMENT.out.neighbor_report
        .map { run_name, _clade, tsv -> tuple(run_name, tsv) }

    // Combine Nextclade and UShER neighbor results with the samplesheet
    CONSENSUS_SUMMARY(
        NEXTCLADE.out.nextclade_csv.join(neighbor_report),
        prepared_samplesheet
    )

    CONSENSUS_SUMMARY.out.final_results.view { "Final results: ${it[1]}" }

    emit:
    run_name = channel.value(run)
}
