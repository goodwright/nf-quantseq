process RANDOM_PRIMING {
    tag "$meta.id"
    label 'process_low'

    // remove_random_priming.py needs only Python 3 and, for its QC plots, matplotlib
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/matplotlib:3.5.1' :
        'quay.io/biocontainers/matplotlib:3.5.1' }"

    input:
    tuple val(meta), path(pos_bedgraph)
    tuple val(meta), path(neg_bedgraph)
    path fasta
    path fasta_fai

    output:
    tuple val(meta), path("${prefix}.artefactsannotated.bed")       , emit: artefactsannotated_bed
    tuple val(meta), path("${prefix}.filteredunique.bed")           , emit: filteredunique_bed
    tuple val(meta), path('*.log')                                  , emit: log
    tuple val(meta), path('*.pdf')                                  , emit: plots
    path "versions.yml"                                             , emit: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    remove_random_priming.py \
        --bg_pos $pos_bedgraph \
        --bg_neg $neg_bedgraph \
        --output ${prefix}.bed \
        --fasta $fasta \
        --fasta_fai $fasta_fai \
        $args \
        2>&1 | tee remove_random_priming.log >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}
