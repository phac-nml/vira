// To track filtered out samples
//  Sample naming (ex. barcode to sample name from metadata for Nanopore) is done before this process
process TRACK_FILTERED_SAMPLES {
    label 'process_single'
    tag "$meta.id"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/coreutils:8.31--h14c3975_0'
        : 'biocontainers/coreutils:8.31--h14c3975_0' }"

    input:
    tuple val(meta), path(fastq)
    val fail_message

    output:
    path "*.status.csv", emit: csv

    script:
    def irida_id = meta.irida_id ?: meta.id
    """
    cat <<-END_STATUS > ${meta.id}.status.csv
    sample,qc_pass,irida_id
    ${meta.id},${fail_message},${irida_id}
    END_STATUS
    """

    stub:
    """
    touch ${meta.id}.status.csv
    """
}
