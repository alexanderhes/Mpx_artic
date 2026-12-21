process READ_STATS {
    debug true
    publishDir "${params.output_dir}/${run_name}/minion/read_stats", mode: 'copy'

    input:
    tuple val(sample_id), path(raw_fastq), val(run_name), val(barcode), path(filtered_fastq), path(bam_file)

    output:
    tuple val(sample_id), val(run_name), val(barcode), path("${barcode}_${sample_id}_read_stats.tsv"), emit: read_stats
    tuple val(sample_id), val(run_name), val(barcode), path("${barcode}_${sample_id}_read_lengths.tsv"), emit: read_lengths
    tuple val(sample_id), val(run_name), val(barcode), path("${barcode}_${sample_id}_read_lengths.tsv"), path("${barcode}_${sample_id}_read_stats.tsv"), emit: length_plot_input

    script:
    """
    echo "Debug: Starting READ_STATS for sample ${sample_id}"

    # Reads mapped to the reference, from the primer-trimmed BAM
    mapped_count=\$(samtools view -F 2308 -c ${bam_file})

    # Read counts and read-length metrics in one pass over the raw FASTQs,
    # plus the binned length histogram used by PLOT_READ_LENGTHS
    python3 ${projectDir}/bin/read_length_stats.py \\
        --raw-dir "${raw_fastq}" \\
        --filtered "${filtered_fastq}" \\
        --mapped-reads "\${mapped_count}" \\
        --sample "${barcode}_${sample_id}" \\
        --prefix "${barcode}_${sample_id}"
    """
}
