process COUNT_PAS_READS {
    tag "$meta_b.id"
    label 'process_low'

    // count_pas_reads.py needs only Python 3 (same image as RANDOM_PRIMING)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/matplotlib:3.5.1' :
        'quay.io/biocontainers/matplotlib:3.5.1' }"

    input:
    tuple val(meta_a), path(sites)
    tuple val(meta_b), path(reads)

    output:
    // Same file name as the bedtools window counts it replaces, so downstream paths keep working
    tuple val(meta_b), path("${prefix}.bed"), emit: overlap
    tuple val(meta_b), path("*.log")        , emit: log
    path  "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta_b.id}_window_${meta_a.id}"
    """
    count_pas_reads.py \\
        --sites $sites \\
        --reads $reads \\
        --output ${prefix}.bed \\
        $args \\
        2> ${prefix}.count_pas_reads.log
    cat ${prefix}.count_pas_reads.log >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}
