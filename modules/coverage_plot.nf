// -------------------------------------------------------------------------
// Per-base depth across the reference, one PNG per sample.
//
// The data comes straight from `artic minion`, which already writes per-base
// coverage and the mask of regions that became N; nothing is recomputed here.
// -------------------------------------------------------------------------
process PLOT_COVERAGE {
    tag "${barcode}_${sample_id}"
    publishDir "${params.output_dir}/${run_name}/coverage", mode: 'copy'

    input:
    tuple val(run_name), val(sample_id), val(barcode), path(coverage_tsv), path(mask_file)

    output:
    tuple val(run_name), path("${barcode}_${sample_id}_coverage.png"), emit: plot

    script:
    """
    Rscript ${projectDir}/bin/coverage_plot.R \\
        "${coverage_tsv}" \\
        "${mask_file}" \\
        "${barcode}_${sample_id}" \\
        ${params.min_depth} \\
        "${barcode}_${sample_id}_coverage.png"
    """
}
