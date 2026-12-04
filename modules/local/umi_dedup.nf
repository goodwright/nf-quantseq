process UMI_DEDUP {
    tag "$meta.id"
    label 'process_medium'

    // umi_tools (for its directional UMI clustering) and pysam
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/umi_tools:1.1.6--py311haab0aaa_0' :
        'quay.io/biocontainers/umi_tools:1.1.6--py311haab0aaa_0' }"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.dedup.bam"), emit: bam
    tuple val(meta), path("*.dedup.log"), emit: log
    path "versions.yml"                 , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    umi_dedup.py \\
        --input $bam \\
        --output ${prefix}.dedup.bam \\
        --log ${prefix}.dedup.log \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        umi_tools: \$(umi_tools --version 2>&1 | sed 's/^.*UMI-tools version: //')
        pysam: \$(python -c 'import pysam; print(pysam.__version__)')
    END_VERSIONS
    """
}
