process REVERSE_COMPLEMENT_READS {
    tag "$meta.id"
    label 'process_low'

    container 'docker.io/amchakrabarti/nf-quantseq:latest'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.revcomp.fastq.gz'), emit: reads
    tuple val(meta), path('*.revcomp.log')     , emit: log
    path "versions.yml"                        , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    reverse_complement_reads.py \\
        --input $reads \\
        --output ${prefix}.revcomp.fastq.gz \\
        $args \\
        2>&1 | tee ${prefix}.revcomp.log >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
