process APA_QUANTIFY {
    tag "${sample_ids.size()} samples"
    label 'process_medium'

    // R + data.table are already in the pipeline image
    container 'docker.io/amchakrabarti/nf-quantseq:latest'

    input:
    tuple val(sample_ids), path(counts, stageAs: 'counts/?/*')

    output:
    path "${prefix}.pas_counts.tsv" , emit: pas_counts
    path "${prefix}.pas_cpm.tsv"    , emit: pas_cpm
    path "${prefix}.pas_usage.tsv"  , emit: pas_usage
    path "${prefix}.gene_apa.tsv"   , emit: gene_apa
    path "${prefix}.apa_summary.tsv", emit: summary
    path "*.log"                    , emit: log
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: 'apa'
    def count_list = (counts instanceof List ? counts : [counts]).join(',')
    """
    apa_quantify.R \\
        --counts ${count_list} \\
        --samples ${sample_ids.join(',')} \\
        --prefix ${prefix} \\
        $args \\
        2>&1 | tee ${prefix}.apa_quantify.log >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        r-data.table: \$(Rscript -e "cat(as.character(packageVersion('data.table')))")
    END_VERSIONS
    """
}
