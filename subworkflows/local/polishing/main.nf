include { BOWTIE2_BUILD        } from '../../../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN        } from '../../../modules/nf-core/bowtie2/align/main'
include {SAMTOOLS_VIEW         } from '../../../modules/nf-core/samtools/view/main'
include {SAMTOOLS_SORT         } from '../../../modules/nf-core/samtools/sort/main'
include {SAMTOOLS_COLLATEFASTQ } from '../../../modules/nf-core/samtools/collatefastq/main'
include {PYPOLCA_RUN           } from '../../../modules/nf-core/pypolca/run/main'


workflow POLISHING {

    take:
    samplesheet_fasta // channel fasta: [[id:sample, genus, family, order, class, phylum, single_end:false], sample_corrected.fasta]
    samplesheet_reads_fasta // channel reads_fasta: [[id:sample, genus, family, order, class, phylum, single_end:false], [sample_R1.fastp.fastq.gz, sample_R2.fastp.fastq.gz], sample_corrected.fasta]
    decontaminated_bed // channel bed: [[id:sample, genus, family, order, class, phylum, single_end:false], sample_corrected.bed]
    decontaminated_fasta // channel fasta: [[id:sample, genus, family, order, class, phylum, single_end:false], sample_corrected.fasta]

    main:
    // bowtie2 build indexes the fasta file and has as input tuple val(meta), path(fasta). We can directly use ch_samplesheet_fasta
    BOWTIE2_BUILD ( samplesheet_fasta )

    // bowtie2 align aligns the reads to the reference and has as input:
    // tuple val(meta), path(reads)
    // tuple val(meta2), path(index)
    // tuple val(meta3), path(fasta)
    // val  save_unaligned
    // val  sort_bam

    def ch_align_input = samplesheet_reads_fasta
        .join( BOWTIE2_BUILD.out.index )   // [ meta, reads, fasta, index ]
        .multiMap { meta, reads, fasta, index ->
            reads: [ meta, reads ]
            index: [ meta, index ]
            fasta: [ meta, fasta ]
        }

    BOWTIE2_ALIGN ( ch_align_input.reads, ch_align_input.index, ch_align_input.fasta, params.save_unaligned, params.sort_bam )

    def ch_view_input = BOWTIE2_ALIGN.out.bam
        .join( decontaminated_bed )
        .multiMap { meta, bam, bed ->
            bam: [ meta, bam, [] ]
            bed: [ meta, bed ]
        }

    // samtools view is used to filter the bam file to only retain the reads that map to the
    // decontaminated contigs. To do this it needs the BED file generated in decontaminated contigs extraction.

    SAMTOOLS_VIEW (
        ch_view_input.bam,      // [ meta, bam, [] ]  -> no index needed for -L
        [ [:], [], [] ],        // fasta, fai: not needed for BAM
        [ [:], [] ],            // qname: not used
        ch_view_input.bed,      // [ meta, bed ]
        'bai'                      // index_format: don't index the output
    )

    // collate fastq is used to transform the filtered bam in fastq files making sure that the reads pairs are preserved.
    // the inputs are:
    // tuple val(meta), path(bam)
    // tuple val(meta2), path(fasta), path(fai)
    // val interleave

    SAMTOOLS_COLLATEFASTQ (
        SAMTOOLS_VIEW.out.bam,
        [ [:], [], [] ],            // fasta, fai: not needed for BAM
        false                       // interleave: don't interleave the output fastq files - emit R1 and R2 separately
    )

    // Now we run pypolca using the extracted reads and the decontaminated fasta emitted by the decontaminated contig extraction subworkflow.
    // The inputs are:
    // tuple val(meta) , path(contigs), path(reads)

    def ch_input_pypolca = decontaminated_fasta
        .join( SAMTOOLS_COLLATEFASTQ.out.fastq )
        .view { item -> "pypolca input:       ${item}" }

    PYPOLCA_RUN (ch_input_pypolca)

    emit:
    bam      = BOWTIE2_ALIGN.out.bam           // channel: [ val(meta), [ bam ] ]
    samtools_bam = SAMTOOLS_VIEW.out.bam.view { item -> "samtools_view:       ${item}" }                // channel: [ val(meta), [ bam ] ]
    samtools_fastq = SAMTOOLS_COLLATEFASTQ.out.fastq.view { item -> "collate_fastq:       ${item}" }    // channel:
    pypolca_assembly = PYPOLCA_RUN.out.polished.view { item -> "pypolca_assembly:       ${item}" }                // channel: [ val(meta), [ fasta ] ]
}
