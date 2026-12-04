process CONTIGLISTCREATION {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/44/444030c2153b24c9ff3632f2d69618dcae20ea41d442b182d536965997427ffc/data' :
        'community.wave.seqera.io/library/gawk:5.4.1--ad0937af1dba8a35' }"

    input:
    tuple val(meta), path(busco_full_table), path(taxonomy_csv), path(core_csv)

    output:
    tuple val(meta), path("${prefix}_contig_ids.txt"), emit: contig_list
    tuple val("${task.process}"), val('gawk'), eval("awk -Wversion | sed '1!d; s/.*Awk //; s/,.*//'"), topic: versions, emit: versions_gawk

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    {
        awk -F',' '{gsub(/"/,"")} NR==1 {for (i=1; i<=NF; i++) if (\$i=="id") c=i; next} \$c!="" {print \$c}' ${taxonomy_csv}
        awk -F',' '{gsub(/"/,"")} NR==1 {for (i=1; i<=NF; i++) if (\$i=="id") c=i; next} \$c!="" {print \$c}' ${core_csv}
        awk -F'\\t' '/^# Busco id/ {sub(/^# /,""); for (i=1; i<=NF; i++) if (\$i=="Sequence") c=i; next} /^#/ {next} \$c!="" {print \$c}' ${busco_full_table}
    } | LC_ALL=C sort -u > ${prefix}_contig_ids.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_contig_ids.txt
    """
}
