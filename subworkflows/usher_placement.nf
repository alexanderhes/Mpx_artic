// -------------------------------------------------------------------------
// UShER phylogenetic placement, for ONE clade.
// Shared by the ARTIC and consensus workflows.
//
// The ARTIC workflow invokes this once per clade present in the run (see
// workflows/artic.nf), so a single run can place some samples in the clade I
// tree and others in the clade II tree. The clade is a plain value here, not
// a channel: each invocation handles exactly one clade, which keeps the
// intermediate processes free of clade plumbing.
//
// The reference, mask and tree must all agree: `usher` needs the VCF to be in
// the same coordinate system as the tree it is placing into.
// -------------------------------------------------------------------------

include { USHER_DOWNLOAD }      from '../modules/usher_download'
include { USHER_ALIGN }         from '../modules/usher_align'
include { USHER_MSA }           from '../modules/usher_msa'
include { USHER_MAKE_VCF }      from '../modules/usher_make_vcf'
include { USHER_MASK_VCF }      from '../modules/usher_mask_vcf'
include { USHER_PLACE }         from '../modules/usher_place'
include { USHER_REPORT }        from '../modules/usher_report'

workflow USHER_PLACEMENT {
    take:
    combined_fasta  // (run_name, combined consensus fasta) for this clade only
    samplesheet     // path to samplesheet (contains SampleDate)
    clade           // 'I' or 'II'

    main:
    def assets = params.clade_assets[clade]

    // Download this clade's global tree and metadata
    USHER_DOWNLOAD(combined_fasta.map { run_name, _fasta -> tuple(run_name, clade) })

    // Align combined consensus sequences against this clade's reference
    USHER_ALIGN(
        combined_fasta,
        file(assets.usher_ref)
    )

    // Build padded MSA from SAM
    USHER_MSA(
        USHER_ALIGN.out.sam_file,
        file(assets.usher_ref)
    )

    // Generate VCF from MSA
    USHER_MAKE_VCF(
        USHER_MSA.out.msa_fasta
    )

    // Mask problem sites from VCF, using this clade's mask
    USHER_MASK_VCF(
        USHER_MAKE_VCF.out.raw_vcf,
        file(assets.usher_mask)
    )

    // Place samples in the global tree and generate reports
    usher_place_input = USHER_MASK_VCF.out.masked_vcf
        .map { run_name, vcf -> tuple(run_name, clade, vcf) }
        .combine(USHER_DOWNLOAD.out.pb_file.map  { _r, _c, pb -> pb })
        .combine(USHER_DOWNLOAD.out.metadata.map { _r, _c, md -> md })

    USHER_PLACE(usher_place_input)

    // Closest-neighbor R report
    usher_report_input = USHER_PLACE.out.optimized_nwk
        .map { run_name, _c, nwk -> tuple(run_name, nwk) }
        .join(combined_fasta)
        .map { run_name, nwk, fasta -> tuple(run_name, clade, nwk, fasta) }
        .combine(USHER_DOWNLOAD.out.metadata.map { _r, _c, md -> md })

    USHER_REPORT(usher_report_input, samplesheet)

    emit:
    neighbor_report = USHER_REPORT.out.neighbor_report  // (run_name, clade, tsv)
    optimized_nwk   = USHER_PLACE.out.optimized_nwk
    final_report    = USHER_PLACE.out.final_report
}
