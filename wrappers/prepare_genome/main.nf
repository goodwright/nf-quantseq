#!/usr/bin/env nextflow
/*
========================================================================================
    nf-quantseq: standalone genome preparation
========================================================================================
    Builds the reference files the QuantSeq pipeline needs (uncompressed FASTA and
    GTF, FASTA index, STAR index) so they can be generated once per genome and
    reused by many QuantSeq runs. On Flow this is registered as its own pipeline
    (prepares_genome), and QUANTSEQ picks up its outputs through the
    "from_execution" genome section of flow/schema.json.

    Usage:
        nextflow run wrappers/prepare_genome/main.nf \
            --fasta genome.fa.gz --gtf annotation.gtf.gz --outdir results
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

include { PREPARE_GENOME } from '../../subworkflows/local/prepare_genome.nf'

workflow {
    if (!params.fasta) { exit 1, "Required parameter not specified: --fasta" }
    if (!params.gtf)   { exit 1, "Required parameter not specified: --gtf" }

    PREPARE_GENOME(
        file(params.fasta, checkIfExists: true),
        file(params.gtf, checkIfExists: true),
        params.star_index ? file(params.star_index, checkIfExists: true) : null,
        params.fasta_fai  ? file(params.fasta_fai,  checkIfExists: true) : null
    )
}
