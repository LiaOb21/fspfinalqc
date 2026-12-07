include { BOWTIE2_BUILD } from '../../../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN   } from '../../../modules/nf-core/bowtie2/align/main'
include {SAMTOOLS_VIEW  } from '../../../modules/nf-core/samtools/view/main'
include {SAMTOOLS_SORT  } from '../../../modules/nf-core/samtools/sort/main'
include {SAMTOOLS_FASTQ } from '../../../modules/nf-core/samtools/fastq/main'


workflow POLISHING {

    take:
//    ch_samplesheet // channel samplesheet: [[id:sample, genus, family, order, class, phylum, single_end:false], [sample_R1.fastp.fastq.gz, sample_R2.fastp.fastq.gz]]
    samplesheet_fasta // channel fasta: [[id:sample, genus, family, order, class, phylum, single_end:false], sample_corrected.fasta]
    samplesheet_reads_fasta // channel reads_fasta: [[id:sample, genus, family, order, class, phylum, single_end:false], [sample_R1.fastp.fastq.gz, sample_R2.fastp.fastq.gz], sample_corrected.fasta]
    decontaminated_bed // channel bed: [[id:sample, genus, family, order, class, phylum, single_end:false], sample_corrected.bed]

    main:
    // bowtie2 build indexes the fasta file and has as input tuple val(meta), path(fasta). We can directly use ch_samplesheet_fasta
    BOWTIE2_BUILD ( samplesheet_fasta )

    // bowtie2 align aligns the reads to the reference and has as input:
    // tuple val(meta), path(reads)
    // tuple val(meta2), path(index)
    // tuple val(meta3), path(fasta)
    // val  save_unaligned
    // val  sort_bam

    ch_align_input = samplesheet_reads_fasta
        .join( BOWTIE2_BUILD.out.index )   // [ meta, reads, fasta, index ]
        .multiMap { meta, reads, fasta, index ->
            reads: [ meta, reads ]
            index: [ meta, index ]
            fasta: [ meta, fasta ]
        }

    BOWTIE2_ALIGN ( ch_align_input.reads, ch_align_input.index, ch_align_input.fasta, params.save_unaligned, params.sort_bam )

    ch_view_input = BOWTIE2_ALIGN.out.bam
        .join( decontaminated_bed )
        .multiMap { meta, bam, bed ->
            bam: [ meta, bam, [] ]
            bed: [ meta, bed ]
        }
    SAMTOOLS_VIEW (
        ch_view_input.bam,      // [ meta, bam, [] ]  -> no index needed for -L
        [ [:], [], [] ],        // fasta, fai: not needed for BAM
        [ [:], [] ],            // qname: not used
        ch_view_input.bed,      // [ meta, bed ]
        'bai'                      // index_format: don't index the output
    )

//    SAMTOOLS_INDEX ( SAMTOOLS_SORT.out.bam )

    emit:
    // TODO nf-core: edit emitted channels
    bam      = BOWTIE2_ALIGN.out.bam           // channel: [ val(meta), [ bam ] ]
    // bai      = SAMTOOLS_INDEX.out.bai          // channel: [ val(meta), [ bai ] ]
    // csi      = SAMTOOLS_INDEX.out.csi          // channel: [ val(meta), [ csi ] ]
}
