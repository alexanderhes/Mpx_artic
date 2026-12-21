process ARTIC_MINION {
    tag "${sample_id}"
    errorStrategy { task.exitStatus == 20 ? 'ignore' : 'terminate' }
    publishDir "${params.output_dir}/${run_name}/minion/${barcode}_${sample_id}", mode: 'copy'

    input:
    tuple val(sample_id), path(fastq), val(run_name), val(barcode)
    path bed_file
    path ref_file
    path artic_model_dir

    output:
    tuple val(run_name), path("${barcode}_${sample_id}.*"), emit: all_outputs
    tuple val(run_name), path("${barcode}_${sample_id}.consensus.fasta"), optional: true, emit: consensus
    tuple val(run_name), val(sample_id), val(barcode), path("${barcode}_${sample_id}.primertrimmed.rg.sorted.bam"), optional: true, emit: bam_file
    tuple val(run_name), val(sample_id), val(barcode), path("${barcode}_${sample_id}.sorted.bam"), optional: true, emit: raw_bam
    tuple val(run_name), val(sample_id), val(barcode), path("${barcode}_${sample_id}.pre-normalisation.coverage.tsv"), path("${barcode}_${sample_id}.coverage_mask.txt"), optional: true, emit: coverage



    script:
    // params.artic_model = null means "detect it from the read headers".
    def model_cmd = params.artic_model
        ? """MODEL='${params.artic_model}'
    echo "Clair3 model pinned by params.artic_model: \$MODEL" >&2"""
        : """MODEL=\$(choose_clair3_model.py '${fastq}' '${artic_model_dir}')"""
    """
    ${model_cmd}

    # Record the model actually used, so it reaches the published outputs.
    echo "\$MODEL" > ${barcode}_${sample_id}.clair3_model.txt

    artic minion \
        --model "\$MODEL" \
        --model-dir ${artic_model_dir} \
        --normalise ${params.normalise} \
        --min-depth ${params.min_depth} \
        --threads ${task.cpus} \
        --bed ${bed_file} \
        --ref ${ref_file} \
        --read-file ${fastq} \
        ${barcode}_${sample_id}
    """
}