
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { CAT_FASTQ                            } from '../../../modules/nf-core/cat/fastq/main'
include { SAMTOOLS_VIEW as SAMTOOLS_FILTER_LEN } from '../../../modules/nf-core/samtools/view/main'
include { CHOPPER                              } from '../../../modules/nf-core/chopper/main'
include { SAMTOOLS_INDEX                       } from '../../../modules/nf-core/samtools/index/main'
include { SEQKIT_STATS                         } from '../../../modules/nf-core/seqkit/stats/main'

include { modifyMetaId    } from '../utils_nfcore_oncoseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN MAPPING WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow READS_FILTER {
    // Input channels:
    take:
    cfdna_samplesheet    // Channel: subset of input samplesheet or demux_samplesheet
    input               // Channel: [meta, reads] if FASTQ, [meta, bam, bai] if already mapped
    is_mapped           // Boolean: true to filter mapped BAMs, false to filter FASTQ reads

    main:

    if (is_mapped) {

        ch_bam = cfdna_samplesheet
            .join(input)
            .map { meta, _purity, filter, bam, bai ->
                tuple(meta, bam, bai, filter) }
            .branch { tup ->
                to_filter: tup[3] == "yes"                                // Filter column true
                other: true                                             // Filter column false
            }

        ch_reads_nofilt = ch_bam.other
            .map { meta, bam, bai, _filter ->
                tuple(meta,bam,bai) }

        SAMTOOLS_FILTER_LEN(
            ch_bam.to_filter.map{meta,bam,bai,_filter ->
                def new_meta = modifyMetaId(meta, 'add_suffix', '', '', "_filt")
                tuple(new_meta,bam,bai)},
            [[],[],[]],
            [[],[]],
            [[],[]],
            'bai'
        )
        ch_filt_out = SAMTOOLS_FILTER_LEN.out.bam
            .join(SAMTOOLS_FILTER_LEN.out.bai)

        ch_reads_filtered = ch_filt_out
            .map { meta, bam, bai ->
                def meta_restore =  modifyMetaId(meta, 'remove_suffix', '', '', '_filt')
                tuple(meta_restore, bam, bai)}

        ch_reads_out_final = ch_reads_filtered
            .mix(ch_reads_nofilt)

        ch_stats = channel.empty()

    } else {

        if (params.skip_basecalling) {

            ch_fastq = input
                // Directory input: list the FASTQ files it contains (ubam are excluded)
                .map { meta, reads ->
                    def files = reads.isDirectory() ? reads.listFiles().sort() : [reads]
                    tuple(meta, files.findAll { f -> f.name ==~ /.*\.(fastq|fq)(\.gz)?$/ })
                }
                .filter { _meta, files -> files }
                .branch { meta, files ->
                    multiple: files.size() > 1
                    single: true
                        return tuple(meta, files[0])
                }

            CAT_FASTQ(ch_fastq.multiple.map{ meta, files -> tuple([id: meta.id, single_end: true], files) })

            ch_input = CAT_FASTQ.out.reads.map { meta, file -> tuple(id:meta.id, file)}
                .mix(ch_fastq.single)

        } else {
            input
                .map { meta, reads ->
                    def new_meta = modifyMetaId(meta, 'remove_suffix', '', '', '_pass')
                    tuple(new_meta, reads)
                }
                .set { ch_input }
        }

        ch_cfdna = cfdna_samplesheet
            .join(ch_input)
            .map { meta, _purity, filter, reads ->
                tuple(meta, reads, filter) }

        ch_samplesheet_to_process = ch_cfdna.branch { tup ->
            to_filter: tup[2] == "yes"                                // Filter column true
            other: true                                             // Filter column false
        }

        ch_reads_tofilt = ch_samplesheet_to_process.to_filter
            .map { meta, reads, _filter ->
                def new_meta = modifyMetaId(meta, 'add_suffix', '', '', "_filt")
                tuple(new_meta, reads) }

        ch_reads_nofilt = ch_samplesheet_to_process.other
            .map { meta, reads, _filter ->
                tuple(meta, reads) }

        CHOPPER(
            ch_reads_tofilt,
            []
        )

        ch_filt_out = CHOPPER.out.fastq

        ch_reads_filtered = ch_filt_out
            .map { meta, reads ->
                def meta_restore =  modifyMetaId(meta, 'remove_suffix', '', '', '_filt')
                tuple(meta_restore, reads)}

        ch_reads_out_final = ch_reads_filtered
            .mix(ch_reads_nofilt)

        SEQKIT_STATS(ch_reads_out_final)

        ch_stats = SEQKIT_STATS.out.stats

    }

    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    emit:
    reads     = ch_reads_out_final
    stats     = ch_stats
    versions  = topic_versions_string                            // All tool versions
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
