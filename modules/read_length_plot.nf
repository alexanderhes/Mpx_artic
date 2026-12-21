// Per-sample raw read-length distribution. With no upper length bound in
// guppyplex, this plot is how a prep problem becomes visible: a native run that
// fragmented shows a short-read distribution instead of a peak at the amplicon
// size, which otherwise only surfaces as unexplained low coverage.
process PLOT_READ_LENGTHS {
    tag "${barcode}_${sample_id}"
    publishDir "${params.output_dir}/${run_name}/read_lengths", mode: 'copy'

    input:
    tuple val(sample_id), val(run_name), val(barcode), path(lengths_tsv), path(stats_tsv)

    output:
    tuple val(run_name), path("${barcode}_${sample_id}_read_lengths.png"), emit: plot

    script:
    """
    Rscript ${projectDir}/bin/read_length_plot.R \\
        ${lengths_tsv} \\
        ${stats_tsv} \\
        "${barcode}_${sample_id}" \\
        ${params.min_length} \\
        ${barcode}_${sample_id}_read_lengths.png
    """
}
