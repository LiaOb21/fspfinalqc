include { CONTIGLISTCREATION      } from '../../../modules/local/contiglistcreation/main'
include { SEQTK_SUBSEQ            } from '../../../modules/nf-core/seqtk/subseq/main'
include { SEQTK_COMP              } from '../../../modules/nf-core/seqtk/comp/main'
include { GAWK                    } from '../../../modules/nf-core/gawk/main'


workflow DECONTAMINATED_CONTIG_EXTRACTION {

    take:
    samplesheet_busco_btk
    samplesheet_fasta

        main:
    // Create list of contigs to be retained following blobtoolkit decontamination
    CONTIGLISTCREATION(samplesheet_busco_btk)

    // Pair each assembly with its own contig list
    def ch_seqtk_in = samplesheet_fasta
        .join( CONTIGLISTCREATION.out.contig_list)
        .multiMap { meta, fasta, list ->
            sequences:   [ meta, fasta ]
            filter_list: list
        }

    // Extract retained contigs from the original assembly
    SEQTK_SUBSEQ(ch_seqtk_in.sequences, ch_seqtk_in.filter_list)

    // from the decontaminated fasta, we need to obtain a bed file (needed downstream for samtools)
    SEQTK_COMP( SEQTK_SUBSEQ.out.sequences )

    // transform the seqtk output into a bed file
    GAWK(
        SEQTK_COMP.out.seqtk_stats.map { meta, tsv -> [ meta, tsv, 'bed' ] },
        [],
        false
    )

    emit:
    contig_list = CONTIGLISTCREATION.out.contig_list
    decontaminated_fasta = SEQTK_SUBSEQ.out.sequences
    decontaminated_bed = GAWK.out.output
}
