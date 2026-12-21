// -------------------------------------------------------------------------
// ARTIC mode: raw ONT FASTQ -> consensus -> QC, Nextclade and UShER placement
//
// With params.clade = 'auto' the clade is decided per sample from competitive
// mapping, so one run may mix clades: each sample gets the reference, primer
// scheme and UShER tree of its own clade. With params.clade = 'I' or 'II' the
// choice is forced for every sample and the check only warns on disagreement.
// -------------------------------------------------------------------------

include { GUPPYPLEX } from '../modules/guppyplex'
include { ARTIC_MINION as ARTIC_MINION_I }  from '../modules/artic_minion'
include { ARTIC_MINION as ARTIC_MINION_II } from '../modules/artic_minion'
include { COMBINE_FASTA }                   from '../modules/combine_fasta'
include { COMBINE_FASTA as COMBINE_FASTA_I }  from '../modules/combine_fasta'
include { COMBINE_FASTA as COMBINE_FASTA_II } from '../modules/combine_fasta'
include { NEXTCLADE } from '../modules/nextclade'
include { READ_STATS } from '../modules/read_stats'
include { PLOT_READ_LENGTHS } from '../modules/read_length_plot'
include { PLOT_COVERAGE } from '../modules/coverage_plot'
include { CLADE_CHECK } from '../modules/clade_check'
include { COMBINE_STATS } from '../modules/combine_stats'
include { R_COMBINE_RESULTS } from '../modules/combine_results'
include { DEPTH_STATS }         from '../modules/depth_stats'
include { COMBINE_DEPTH_STATS } from '../modules/combine_depth_stats'
include { USHER_PLACEMENT as USHER_PLACEMENT_I }  from '../subworkflows/usher_placement'
include { USHER_PLACEMENT as USHER_PLACEMENT_II } from '../subworkflows/usher_placement'

workflow ARTIC {
    main:
    // Read the sample sheet
    channel
        .fromPath(params.input_dir)
        .splitCsv(header:true, sep:';')
        .map { row ->
            def result = tuple(row.sample_id, file(row.fastq), row.RunName, row.barcode)
            if (params.debug) println "Debug: Mapped row: ${result}"
            return result
        }
        .set { input_samples }

    // Run Guppyplex
    GUPPYPLEX(input_samples)

    // ---------------------------------------------------------------------
    // Decide each sample's clade
    // ---------------------------------------------------------------------
    if (params.clade_check) {
        CLADE_CHECK(
            GUPPYPLEX.out.filtered_fastq,
            file(params.clade_check_ref_I),
            file(params.clade_check_ref_II)
        )

        CLADE_CHECK.out.check
            .map { _run, _sid, _bc, tsv -> tsv }
            .splitCsv(header: true, sep: '\t')
            .subscribe { row ->
                if (params.clade == 'auto') {
                    if (row.confident != 'yes') {
                        log.warn "LOW CONFIDENCE CLADE: ${row.sample} does not clearly " +
                                 "match either clade (${row.note}); built against clade " +
                                 "${row.effective_clade} assets and placed in that tree, " +
                                 "but treat its placement with caution."
                    }
                }
                else if (row.agrees != 'yes') {
                    log.warn "CLADE MISMATCH: ${row.sample} was run as clade " +
                             "${row.declared_clade} but its reads look like " +
                             "${row.reads_clade} (${row.note}). Reference, primer " +
                             "scheme and tree all follow --clade, so this sample's " +
                             "consensus and placement may be wrong."
                }
            }
    }

    // In 'auto' the mapping chooses; otherwise every sample takes params.clade.
    if (params.clade == 'auto') {
        sample_clade = CLADE_CHECK.out.call
            .map { run_name, sample_id, barcode, eff_clade, _confident ->
                tuple(sample_id, run_name, barcode, eff_clade)
            }
    }
    else {
        sample_clade = GUPPYPLEX.out.filtered_fastq
            .map { sample_id, _fq, run_name, barcode ->
                tuple(sample_id, run_name, barcode, params.clade)
            }
    }

    // Split the samples by the clade they resolved to. ARTIC_MINION is then
    // invoked once per clade with that clade's scheme and reference, which
    // keeps the process definition itself free of clade plumbing.
    by_clade = GUPPYPLEX.out.filtered_fastq
        .map { sample_id, filtered_fastq, run_name, barcode ->
            tuple(sample_id, run_name, barcode, filtered_fastq)
        }
        .join(sample_clade, by: [0, 1, 2])
        .map { sample_id, run_name, barcode, filtered_fastq, eff_clade ->
            tuple(eff_clade, sample_id, filtered_fastq, run_name, barcode)
        }
        .branch {
            cladeI : it[0] == 'I'
            cladeII: it[0] == 'II'
        }

    ARTIC_MINION_I(
        by_clade.cladeI.map { _c, sample_id, filtered_fastq, run_name, barcode ->
            tuple(sample_id, filtered_fastq, run_name, barcode)
        },
        file(params.clade_assets['I'].bed_file),
        file(params.clade_assets['I'].ref_file),
        file(params.artic_model_dir)
    )
    ARTIC_MINION_II(
        by_clade.cladeII.map { _c, sample_id, filtered_fastq, run_name, barcode ->
            tuple(sample_id, filtered_fastq, run_name, barcode)
        },
        file(params.clade_assets['II'].bed_file),
        file(params.clade_assets['II'].ref_file),
        file(params.artic_model_dir)
    )

    // Downstream QC does not care which clade a sample came from.
    minion_bam      = ARTIC_MINION_I.out.bam_file.mix(ARTIC_MINION_II.out.bam_file)
    minion_raw_bam  = ARTIC_MINION_I.out.raw_bam.mix(ARTIC_MINION_II.out.raw_bam)
    minion_coverage = ARTIC_MINION_I.out.coverage.mix(ARTIC_MINION_II.out.coverage)

    // Consensus sequences keep their clade, so each goes to the right tree.
    consensus_with_clade =
        ARTIC_MINION_I.out.consensus.map  { run_name, fasta -> tuple(run_name, 'I',  fasta) }
        .mix(
        ARTIC_MINION_II.out.consensus.map { run_name, fasta -> tuple(run_name, 'II', fasta) })

    read_stats_input = input_samples
        .join(GUPPYPLEX.out.filtered_fastq, by: [0, 2, 3])
        .map { sample_id, run_name, barcode, raw_fastq, filtered_fastq ->
            [run_name, sample_id, barcode, raw_fastq, filtered_fastq]
        }
        .combine(minion_bam, by: [0, 1, 2])
        .map { run_name, sample_id, barcode, raw_fastq, filtered_fastq, bam_file ->
            tuple(sample_id, raw_fastq, run_name, barcode, filtered_fastq, bam_file)
        }

    // Run READ_STATS
    READ_STATS(read_stats_input)

    // Per-sample raw read-length distribution plot
    PLOT_READ_LENGTHS(READ_STATS.out.length_plot_input)

    // Per-sample per-base coverage plot, from artic's own coverage output
    PLOT_COVERAGE(minion_coverage)

    //Create a new input channel for depth stats and depth from unormalized BAM files
    depth_stats_input = input_samples
    .join(GUPPYPLEX.out.filtered_fastq, by: [0, 2, 3])
    .map { sample_id, run_name, barcode, raw_fastq, filtered_fastq ->
        [run_name, sample_id, barcode, raw_fastq, filtered_fastq]
    }
    .combine(minion_raw_bam, by: [0, 1, 2])
    .map { run_name, sample_id, barcode, raw_fastq, filtered_fastq, raw_bam ->
        tuple(sample_id, raw_fastq, run_name, barcode, filtered_fastq, raw_bam)
    }

    DEPTH_STATS(depth_stats_input)

    // ---------------------------------------------------------------------
    // Consensus collection
    //
    // One FASTA with every sample for Nextclade, which types all clades from
    // a single dataset; and one FASTA per clade for UShER, which cannot mix
    // coordinate systems in a single tree.
    // ---------------------------------------------------------------------
    combined_consensus = consensus_with_clade
        .map { run_name, _clade, fasta -> tuple(run_name, fasta) }
        .groupTuple()
        .map { run_name, fastas ->
            [run_name, fastas.flatten(), "${run_name}_combined_consensus.fasta"]
        }

    COMBINE_FASTA(combined_consensus)

    // Run Nextclade on combined consenses
    NEXTCLADE(COMBINE_FASTA.out.combined_fasta)

    clade_I_fasta = consensus_with_clade
        .filter { _run, clade, _fasta -> clade == 'I' }
        .map { run_name, _clade, fasta -> tuple(run_name, fasta) }
        .groupTuple()
        .map { run_name, fastas ->
            [run_name, fastas.flatten(), "${run_name}_cladeI_consensus.fasta"]
        }

    clade_II_fasta = consensus_with_clade
        .filter { _run, clade, _fasta -> clade == 'II' }
        .map { run_name, _clade, fasta -> tuple(run_name, fasta) }
        .groupTuple()
        .map { run_name, fastas ->
            [run_name, fastas.flatten(), "${run_name}_cladeII_consensus.fasta"]
        }

    COMBINE_FASTA_I(clade_I_fasta)
    COMBINE_FASTA_II(clade_II_fasta)

    // Collect all read stats
    all_read_stats = READ_STATS.out.read_stats
        .map { sample_id, run_name, barcode, stats_file ->
            [run_name, "${barcode}_${sample_id}", stats_file]
        }
        .groupTuple()

    // Combine all read stats into a single file
    COMBINE_STATS(all_read_stats)

    // Collect all depth and unormalized read stats
    all_depth_stats = DEPTH_STATS.out.depth_stats
        .map { sample_id, run_name, barcode, depth_stats ->
            [run_name, "${barcode}_${sample_id}", depth_stats]
        }
        .groupTuple()

    // Combine all depth and unormalized read stats into a single file
    COMBINE_DEPTH_STATS(all_depth_stats)

    // Prepare inputs for R_COMBINE_RESULTS
    combined_stats_input  = COMBINE_STATS.out.combined_stats              // (run_name, combined_read_stats.tsv)
    depth_combined_input  = COMBINE_DEPTH_STATS.out.combined_depth_stats  // (run_name, combined_depth_stats.tsv)
    nextclade_input       = NEXTCLADE.out.nextclade_csv                   // (run_name, nextclade_csv)

    // Optional sanity checks
    combined_stats_input.ifEmpty  { error "Combined stats input is empty" }
    depth_combined_input.ifEmpty  { error "Depth combined input is empty" }
    nextclade_input.ifEmpty       { error "Nextclade input is empty" }

    // UShER placement, once per clade, each into its own tree. A clade with no
    // samples simply yields an empty channel and nothing runs for it.
    USHER_PLACEMENT_I(COMBINE_FASTA_I.out.combined_fasta,  file(params.input_dir), 'I')
    USHER_PLACEMENT_II(COMBINE_FASTA_II.out.combined_fasta, file(params.input_dir), 'II')

    // The summary needs one neighbour table, so merge the per-clade ones. Each
    // carries the same header, which collectFile keeps exactly once.
    neighbor_report = USHER_PLACEMENT_I.out.neighbor_report
        .mix(USHER_PLACEMENT_II.out.neighbor_report)
        .map { _run, _clade, tsv -> tsv }
        .collectFile(name: 'combined_closest_neighbor_report.tsv', keepHeader: true, skip: 1)

    // Run R script - combines sequencing QC, Nextclade and UShER neighbor results
    R_COMBINE_RESULTS(
        combined_stats_input,
        depth_combined_input,
        file(params.input_dir),          // samplesheet
        nextclade_input.map { it[1] },   // path to {run_name}.csv
        neighbor_report                  // merged closest neighbor TSV
    )

    R_COMBINE_RESULTS.out.final_results.view { "Final results: ${it}" }

    emit:
    run_name = input_samples.map { it[2] }.first()
}
