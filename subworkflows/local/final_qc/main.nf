include { QUAST                                            } from '../../../modules/nf-core/quast/main'
include { FASTK_FASTK                                      } from '../../../modules/nf-core/fastk/fastk/main'
include { MERQURYFK_MERQURYFK                              } from '../../../modules/nf-core/merquryfk/merquryfk/main'
include { BUSCO_BUSCO                                      } from '../../../modules/nf-core/busco/busco/main'
include { BUSCO_BUSCO as BUSCO_SPECIFIC                    } from '../../../modules/nf-core/busco/busco/main'
include { BOWTIE2_BUILD as BOWTIE2_BUILD_CORRECTED         } from '../../../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN as BOWTIE2_ALIGN_CORRECTED         } from '../../../modules/nf-core/bowtie2/align/main'
include { SAMTOOLS_INDEX                                   } from '../../../modules/nf-core/samtools/index/main'
include { PYDAMAGE_ANALYZE                                 } from '../../../modules/nf-core/pydamage/analyze/main'
include { SAMTOOLS_COVERAGE                                } from '../../../modules/nf-core/samtools/coverage/main'
include { SAMTOOLS_FLAGSTAT                                } from '../../../modules/nf-core/samtools/flagstat/main'
include { COVERAGEVIZ                                      } from '../../../modules/local/coverageviz/main'
include { EXTRACTASSEMBLYMETRICS                           } from '../../../modules/local/extractassemblymetrics/main'
include { CREATE_PROJECT_YAML                              } from '../../../modules/local/createyml/main'
include { SAMTOOLS_INDEX as SAMTOOLS_CSI                   } from '../../../modules/nf-core/samtools/index/main'
include { BLOBTOOLKIT_CREATEBLOBDIR                        } from '../../../modules/local/blobtoolkit_create/main'
include { BLOBTK_SNAIL                                     } from '../../../modules/nf-core/blobtk/snail/main'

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

    // Map samples to their best BUSCO database based on taxonomy
    // BUSCO_SPECIFIC runs BUSCO with a specific lineage for each sample. The lineage is determined based on the sample metadata and the list of available lineages.
    // we attempt to find the most specific available BUSCO database for each sample by walking down the taxonomic hierarchy (family → order → class → phylum).
    // If no matching database is found at any level, we fall back to the lineage specified by params.busco_lineage.

    // Load BUSCO lineages once
    def busco_lineages_file = file(params.lineages_list_file)

    def busco_lineages = busco_lineages_file
        .readLines() as Set

    def ext = "_${params.busco_db_extension}"
    def fallback = params.busco_lineage

    // Add lineage to each sample and split into synchronized channels
    ch_assemblies_with_lineage = corrected_fasta
        .map { meta, assembly ->
            // Find best matching lineage for this sample
            def lineage = ['genus', 'family', 'order', 'class', 'phylum']
                .findResult { level ->
                    def taxon = meta[level]
                    if (!taxon) {
                        log.info "  ${level}: not set"
                        return null
                    }
                    def candidate = "${taxon.toLowerCase()}${ext}".toString()
                    def found = candidate in busco_lineages
                    found ? candidate : null
                } ?: fallback

            // Return tuple with lineage for splitting
            tuple(meta, assembly, lineage)
        }
        .multiMap { meta, assembly, lineage ->
            assemblies: tuple(meta, assembly)
            lineages: lineage
        }

    // Specific BUSCO with per-sample lineage
    BUSCO_SPECIFIC(
        ch_assemblies_with_lineage.assemblies,
        params.busco_mode,
        ch_assemblies_with_lineage.lineages,
        params.busco_lineages_path ?: [],
        params.busco_config_file ?: [],
        params.busco_clean_intermediates
    )

    // bowtie2 build indexes the fasta file and has as input tuple val(meta), path(fasta).
    BOWTIE2_BUILD_CORRECTED ( corrected_fasta )

    // bowtie2 align aligns the reads to the reference and has as input:
    // tuple val(meta), path(reads)
    // tuple val(meta2), path(index)
    // tuple val(meta3), path(fasta)
    // val  save_unaligned
    // val  sort_bam

    def ch_align_input = samplesheet_reads
        .join( corrected_fasta )
        .join( BOWTIE2_BUILD_CORRECTED.out.index )   // [ meta, reads, fasta, index ]
        .multiMap { meta, reads, fasta, index ->
            reads: [ meta, reads ]
            index: [ meta, index ]
            fasta: [ meta, fasta ]
        }

    BOWTIE2_ALIGN_CORRECTED ( ch_align_input.reads, ch_align_input.index, ch_align_input.fasta, params.save_unaligned, params.sort_bam )

    SAMTOOLS_INDEX ( BOWTIE2_ALIGN_CORRECTED.out.bam )

    def ch_pydamage_input = BOWTIE2_ALIGN_CORRECTED.out.bam
        .join( SAMTOOLS_INDEX.out.index )
        .view { item -> "pydamage_input: ${item}" } // to be removed

    PYDAMAGE_ANALYZE ( ch_pydamage_input )

    def ch_samtools_coverage_input_bam = BOWTIE2_ALIGN_CORRECTED.out.bam
        .join( SAMTOOLS_INDEX.out.index )

    SAMTOOLS_COVERAGE (
        ch_samtools_coverage_input_bam,
        [ [:], [], [] ]    // fasta, fai: only needed for CRAM
    )

    SAMTOOLS_FLAGSTAT ( ch_samtools_coverage_input_bam )

    // Run coverage_visualisation.py to visualise the coverage and flagstat metrics produced by samtools.
    // Coverageviz needs a tuple with meta, samtools coverage output (txt) and samtools flagstat output (txt)
    def ch_coverageviz_input = SAMTOOLS_COVERAGE.out.coverage
        .join(SAMTOOLS_FLAGSTAT.out.flagstat)
        .map { meta, coverage, flagstat -> [meta, coverage, flagstat] }

    COVERAGEVIZ ( ch_coverageviz_input )

    // Join all per-sample final QC outputs by meta.id
    def ch_metrics_input = BUSCO_BUSCO.out.short_summaries_txt
        .join(BUSCO_SPECIFIC.out.short_summaries_txt)
        .join(QUAST.out.results)
        .join(MERQURYFK_MERQURYFK.out.qv)
        .join(MERQURYFK_MERQURYFK.out.stats)
        .join(COVERAGEVIZ.out.summary)

    EXTRACTASSEMBLYMETRICS( ch_metrics_input )

    // Merge all per-sample rows into one CSV (collectFile handles the header)
    def ch_all_metrics = EXTRACTASSEMBLYMETRICS.out.metrics_row.collectFile(
        name: 'assembly_metrics.tsv',
        keepHeader: true,
        skip: 1,  // skip header in all but first file
        sort: { it.name }, // sort by sample id
        storeDir: "${params.outdir}/QC"
    )

    CREATE_PROJECT_YAML ( corrected_fasta )
    SAMTOOLS_CSI ( BOWTIE2_ALIGN_CORRECTED.out.bam )

    def ch_blobtoolkit_input = corrected_fasta
        .join(BOWTIE2_ALIGN_CORRECTED.out.bam)
        .join(BUSCO_SPECIFIC.out.full_table)
        .join(CREATE_PROJECT_YAML.out.yaml)
        .join(SAMTOOLS_CSI.out.index)
        .map { meta, fasta, bam, busco, yaml, index -> [meta, fasta, bam, busco, yaml, index] }
        .view { item -> "blobtoolkit_input: ${item}" } // to be removed

    BLOBTOOLKIT_CREATEBLOBDIR ( ch_blobtoolkit_input )

    def ch_snail_input = corrected_fasta
        .join(BUSCO_SPECIFIC.out.full_table)
        .join(BLOBTOOLKIT_CREATEBLOBDIR.out.blobdir)
        .multiMap { meta, fasta, busco, blobdir ->
            fasta: [meta, fasta, busco]
            blobdir: [meta, blobdir]
        }

    BLOBTK_SNAIL ( ch_snail_input.fasta, ch_snail_input.blobdir, params.blobtk_snail_format )


    emit:
    // TODO nf-core: edit emitted channels
//    bam      = SAMTOOLS_SORT.out.bam           // channel: [ val(meta), [ bam ] ]
//    bai      = SAMTOOLS_INDEX.out.bai          // channel: [ val(meta), [ bai ] ]
//    csi      = SAMTOOLS_INDEX.out.csi          // channel: [ val(meta), [ csi ] ]
    quast    = QUAST.out.results.view {item -> "quast: ${item}" }
    fastk    = FASTK_FASTK.out.hist.view {item -> "fastk: ${item}" }
    merqury  = MERQURYFK_MERQURYFK.out.stats.view {item -> "merqury: ${item}" }
    busco    = BUSCO_BUSCO.out.short_summaries_txt.view {item -> "busco: ${item}" }
    busco_specific = BUSCO_SPECIFIC.out.short_summaries_txt.view {item -> "busco_specific: ${item}" }
    bowtie_bam = BOWTIE2_ALIGN_CORRECTED.out.bam.view {item -> "bowtie_bam: ${item}" }
    pydamage_csv = PYDAMAGE_ANALYZE.out.csv.view {item -> "pydamage_csv: ${item}" }
    assembly_metrics                                     = ch_all_metrics
}
