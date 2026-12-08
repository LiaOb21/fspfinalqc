include { QUAST                                            } from '../../../modules/nf-core/quast/main'
include { FASTK_FASTK                                      } from '../../../modules/nf-core/fastk/fastk/main'
include { MERQURYFK_MERQURYFK                              } from '../../../modules/nf-core/merquryfk/merquryfk/main'
include { BUSCO_BUSCO                                      } from '../../../modules/nf-core/busco/busco/main'
include { BUSCO_BUSCO as BUSCO_SPECIFIC                    } from '../../../modules/nf-core/busco/busco/main'
include { BOWTIE2_BUILD                                    } from '../../../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN                                    } from '../../../modules/nf-core/bowtie2/align/main'
//include { COVERAGEVIZ                                      } from '../../../modules/local/coverageviz/main'
//include { EXTRACTASSEMBLYMETRICS                           } from '../../../modules/local/extractassemblymetrics/main'
include { PYDAMAGE_ANALYZE                                  } from '../../../modules/nf-core/pydamage/analyze/main'


workflow FINAL_QC {

    take:
    corrected_fasta
    samplesheet_reads

    main:

    QUAST ( corrected_fasta, [ [], [] ], [ [], [] ] )

    FASTK_FASTK ( samplesheet_reads )

    def ch_merqury_input = FASTK_FASTK.out.hist
        .join( FASTK_FASTK.out.ktab )
        .join( corrected_fasta )
        .map { meta, hist, ktab, fasta -> [meta, hist, ktab, fasta, []] }
        .view { item -> "merqury_input: ${item}" } // to be removed

    MERQURYFK_MERQURYFK ( ch_merqury_input, [[:],[]], [[:],[]] )

    BUSCO_BUSCO ( corrected_fasta, params.busco_mode, params.busco_lineage, params.busco_lineages_path ?:[], params.busco_config_file ?:[], params.busco_clean_intermediates)

//    SAMTOOLS_INDEX ( SAMTOOLS_SORT.out.bam )

    emit:
    // TODO nf-core: edit emitted channels
//    bam      = SAMTOOLS_SORT.out.bam           // channel: [ val(meta), [ bam ] ]
//    bai      = SAMTOOLS_INDEX.out.bai          // channel: [ val(meta), [ bai ] ]
//    csi      = SAMTOOLS_INDEX.out.csi          // channel: [ val(meta), [ csi ] ]
    quast    = QUAST.out.results.view {item -> "quast: ${item}" }
    fastk    = FASTK_FASTK.out.hist.view {item -> "fastk: ${item}" }
    merqury  = MERQURYFK_MERQURYFK.out.stats.view {item -> "merqury: ${item}" }
    busco    = BUSCO_BUSCO.out.short_summaries_txt.view {item -> "busco: ${item}" }
}
