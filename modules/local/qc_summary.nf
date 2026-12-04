process QC_SUMMARY {
    tag "${sample_ids.size()} samples"
    label 'process_low'

    // R + data.table are already in the pipeline image
    container 'docker.io/amchakrabarti/nf-quantseq:latest'

    input:
    tuple val(sample_ids), path(cutadapt_logs, stageAs: 'cutadapt/?/*'), path(star_logs, stageAs: 'star_log/?/*'), path(gene_counts, stageAs: 'gene_counts/?/*'), path(pas_counts, stageAs: 'pas/?/*'), path(dedup_logs, stageAs: 'dedup/?/*')
    path gtf

    output:
    path "${prefix}.qc_summary.tsv", emit: summary
    path "*.log"                   , emit: log
    path "versions.yml"            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: 'quantseq'
    def as_list = { x -> (x instanceof List ? x : [x]).join(',') }
    def dedup_list = dedup_logs instanceof List ? dedup_logs : [dedup_logs]
    def dedup_arg = dedup_list ? "--dedup_logs ${dedup_list.join(',')}" : ''
    """
    qc_summary.R \\
        --samples ${sample_ids.join(',')} \\
        --cutadapt ${as_list(cutadapt_logs)} \\
        --star_logs ${as_list(star_logs)} \\
        --gene_counts ${as_list(gene_counts)} \\
        --pas_counts ${as_list(pas_counts)} \\
        ${dedup_arg} \\
        --gtf $gtf \\
        --prefix ${prefix} \\
        $args \\
        2>&1 | tee ${prefix}.qc_summary.log >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}
