/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                          } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap                 } from 'plugin/nf-schema'
include { paramsSummaryMultiqc             } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML           } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText           } from '../subworkflows/local/utils_nfcore_fspfinalqc_pipeline'
include { DECONTAMINATED_CONTIG_EXTRACTION } from '../subworkflows/local/decontaminated_contig_extraction/main'
include { POLISHING                        } from '../subworkflows/local/polishing/main'
include { FINAL_QC                         } from '../subworkflows/local/final_qc/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow FSPFINALQC {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    ch_samplesheet_fasta // channel: samplesheet with fasta files
    ch_samplesheet_reads_fasta // channel: samplesheet with reads and fasta files
    ch_samplesheet_busco_btk // channel: samplesheet with busco and btk tables
    ch_samplesheet_btk_plots // channel: samplesheet with btk plots
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    ch_samplesheet.view { item -> "samplesheet: ${item}" } // to be removed
    ch_samplesheet_fasta.view       { item -> "fasta:       ${item}" } // to be removed
    ch_samplesheet_reads_fasta.view { item -> "reads_fasta: ${item}" } // to be removed
    ch_samplesheet_busco_btk.view   { item -> "busco_btk:   ${item}" } // to be removed
    ch_samplesheet_btk_plots.view   { item -> "btk_plots:   ${item}" } // to be removed

    //
    // SUBWORKFLOW: Extract decontaminated contigs
    //
    DECONTAMINATED_CONTIG_EXTRACTION(
        ch_samplesheet_busco_btk,
        ch_samplesheet_fasta
    )

    //
    // SUBWORKFLOW: Run polishing
    //
    POLISHING(
        ch_samplesheet_fasta,
        ch_samplesheet_reads_fasta,
        DECONTAMINATED_CONTIG_EXTRACTION.out.decontaminated_bed,
        DECONTAMINATED_CONTIG_EXTRACTION.out.decontaminated_fasta
    )

    //
    // SUBWORKFLOW: Run final QC
    //
    FINAL_QC(
        POLISHING.out.pypolca_assembly,
        POLISHING.out.samtools_fastq
    )

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Collate and save software versions
    //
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

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'fspfinalqc_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'fspfinalqc'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
