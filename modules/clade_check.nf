// -------------------------------------------------------------------------
// Clade check: map a subsample of reads competitively against both clade
// references and decide which clade this barcode belongs to.
//
// With params.clade = 'auto' (the default) the result SELECTS this sample's
// reference, primer scheme and UShER tree, so one run can carry samples from
// different clades. With params.clade = 'I' or 'II' the choice is forced and
// this step only warns when the reads disagree.
//
// 'confident' is tracked separately from the clade itself: a sample that is
// not clearly either clade -- a different orthopoxvirus, say -- still needs
// some reference to be built against, but has no meaningful neighbour in
// either clade's tree, so it is left out of the phylogenetic placement.
// -------------------------------------------------------------------------
process CLADE_CHECK {
    tag "${sample_id}"
    publishDir "${params.output_dir}/${run_name}/clade_check", mode: 'copy'

    input:
    tuple val(sample_id), path(filtered_fastq), val(run_name), val(barcode)
    path ref_clade_i
    path ref_clade_ii

    output:
    tuple val(run_name), val(sample_id), val(barcode), path("${barcode}_${sample_id}_clade_check.tsv"), emit: check
    // The clade whose reference, scheme and tree this sample should use, and
    // whether the call is firm enough to place it in a tree at all.
    tuple val(run_name), val(sample_id), val(barcode), env('EFF_CLADE'), env('CONFIDENT'), emit: call

    script:
    """
    # Both references in ONE index, so minimap2 assigns each read to whichever
    # it matches better. Mapping to each reference in turn would not separate
    # them: the clades are ~97% identical, so nearly every read maps to both.
    cat ${ref_clade_i} ${ref_clade_ii} > both_clades.fasta

    # A few thousand reads settle this; no need to map the whole library.
    head -n \$(( ${params.clade_check_reads} * 4 )) ${filtered_fastq} > subsample.fastq

    # -F 2308 keeps primary, mapped, non-supplementary alignments only, so each
    # read is counted once and lands on exactly one reference.
    minimap2 -ax map-ont -t ${task.cpus} --secondary=no both_clades.fasta subsample.fastq 2> minimap2.err \\
        | samtools view -F 2308 - \\
        | awk -F'\\t' '{ n[\$3]++ } END { for (r in n) print r "\\t" n[r] }' > counts.tsv

    python3 ${projectDir}/bin/clade_check.py \\
        --counts counts.tsv \\
        --reads-checked \$(( \$(wc -l < subsample.fastq) / 4 )) \\
        --name-clade-i  "\$(head -1 ${ref_clade_i}  | sed 's/^>//; s/[[:space:]].*//')" \\
        --name-clade-ii "\$(head -1 ${ref_clade_ii} | sed 's/^>//; s/[[:space:]].*//')" \\
        --declared ${params.clade} \\
        --sample "${barcode}_${sample_id}" \\
        --default-clade ${params.clade_default} \\
        --output "${barcode}_${sample_id}_clade_check.tsv" \\
        --clade-out clade_call.txt

    EFF_CLADE=\$(cut -f1 clade_call.txt)
    CONFIDENT=\$(cut -f2 clade_call.txt)
    """
}
