/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { NASVAR_PIPELINE        } from '../../../modules/local/nasvar/main.nf'
include { NASVAR_COVERAGE        } from '../../../modules/local/nasvar/main.nf'
include { NASVAR_KARYOTYPE       } from '../../../modules/local/nasvar/main.nf'
include { NASVAR_MAF             } from '../../../modules/local/nasvar/main.nf'
include { BEDTOOLS_INTERSECT_MAF } from '../../../modules/local/nasvar/main.nf'
include { modifyMetaId           } from '../../../subworkflows/local/utils_nfcore_oncoseq_pipeline/main.nf'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW: ONLY COMPATIBLE WITH HG38 AND HS1
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NASVAR {

    take:
    bam        // channel: from mapping workflow, includes index
    bed        // snp vcf from Clair3
    bed_nopadding
    ref         // reference channel with index
    ref_index

    main:

    // Intersect the MAF sites with the target bed file

    // ch_chr_names = bed
    //     .map { meta, bedfile, _padding, _low_fidelity ->
    //         def chr= bedfile.readLines().first().split('\t')[0].contains('chr') ? true : false
    //         tuple(meta, chr)
    //     }

    ch_bed = bed
        .map { meta, bedfile, _padding, _low_fidelity ->
            tuple(meta, bedfile)
        }

    ch_ref_id = ref
        .filter { meta, _fasta -> meta.id == 'hs1' || meta.id == 'hg38' }
        .map { meta, _fasta -> meta.id }

    ch_in_maf_prepare = ch_bed
        .combine(ch_ref_id)
        .groupTuple(by:1)
        .map { meta, bedfile, ref_id ->
             def meta_bed = bedfile.baseName
            tuple(id: meta_bed, bedfile, ref_id, meta.id)}

    BEDTOOLS_INTERSECT_MAF(ch_in_maf_prepare)

    ch_maf_intersected = BEDTOOLS_INTERSECT_MAF.out.maf_sites
        .transpose()
        .map { _meta, sample, maf ->
            tuple(id:sample, maf)}

    if (params.realtime >= 72) {

        ch_in_coverage = bam
            .combine(ch_ref_id)

        NASVAR_COVERAGE(ch_in_coverage)

        ch_maf_in = bam
            .join(ch_bed)
            .join(ch_maf_intersected)
            .combine(ch_ref_id)

        NASVAR_MAF(ch_maf_in)

        ch_in_karyotype = NASVAR_COVERAGE.out.cov
            .combine(ch_ref_id)
            .join(NASVAR_MAF.out.maf)
            .join(ch_maf_intersected)

        NASVAR_KARYOTYPE(ch_in_karyotype)

        ch_karyo_json = NASVAR_KARYOTYPE.out.json
        ch_karyo_baf_plot = NASVAR_KARYOTYPE.out.karyo_baf

        ch_versions = NASVAR_COVERAGE.out.versions
            .mix(NASVAR_MAF.out.versions)
            .mix(NASVAR_KARYOTYPE.out.versions)
            .mix(BEDTOOLS_INTERSECT_MAF.out.versions)
    } else {

        ch_in = bam
            .join(bed)
            .join(bed_nopadding)
            .join(ch_maf_intersected)
            .map { meta, bamfile, bai, bedfile, _padding, _lowfid, bednopad, maf ->
                tuple(meta, bamfile, bai, bedfile, bednopad, maf)}

        ch_ref = ref
            .filter { meta, _fasta -> meta.id == 'hs1' || meta.id == 'hg38' }

        ch_ref_index = ref_index
            .filter { meta, _fai -> meta.id == 'hs1' || meta.id == 'hg38' }

        NASVAR_PIPELINE(
            ch_in,
            ch_ref,
            ch_ref_index
        )

        ch_versions = NASVAR_PIPELINE.out.versions
            .mix(BEDTOOLS_INTERSECT_MAF.out.versions)

        ch_karyo_json = NASVAR_PIPELINE.out.json
        ch_karyo_baf_plot = NASVAR_PIPELINE.out.karyotype_baf_svg
    }

    emit:
    json                   = ch_karyo_json
    baf_plot               = ch_karyo_baf_plot
    versions               = ch_versions

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
