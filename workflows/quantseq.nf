include { FASTQC  } from '../modules/nf-core/modules/fastqc/main.nf'
include { CUTADAPT as CUTADAPT_ADAPTERS } from '../modules/nf-core/modules/cutadapt/main.nf'
include { PREPARE_GENOME } from '../subworkflows/local/prepare_genome.nf'
include { GET_POLYA_READS } from '../subworkflows/local/get_polya_reads.nf'
include { STAR_ALIGN } from '../modules/nf-core/modules/star/align/main.nf'
include { POLYA_COVERAGE } from '../subworkflows/local/polya_coverage.nf'
include { GENERATE_COUNT_TABLE } from '../subworkflows/local/generate_count_table.nf'
include { APA_QUANTIFY } from '../modules/local/apa_quantify.nf'
include { QC_SUMMARY } from '../modules/local/qc_summary.nf'
include { PREPARE_READS } from '../modules/local/prepare_reads.nf'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_POLYA } from '../modules/nf-core/modules/samtools/index/main.nf'
include { UMI_DEDUP as UMI_DEDUP_POLYA } from '../modules/local/umi_dedup.nf'

workflow QUANTSEQ {

    // ==========
    // Inputs
    // ==========

    if (!params.input) { exit 1, "Required parameter not specified: --input" }
    if (!(params.cluster_method in ['reduce', 'nms'])) {
        exit 1, "--cluster_method must be 'reduce' or 'nms', not '${params.cluster_method}'"
    }

    // --input is either a samplesheet CSV (what Flow passes: sample,fastq_1[,fastq_2])
    // or a FASTQ glob (e.g. 'testdata/*.fastq.gz') for command-line use.
    // QuantSeq REV is single-end: only fastq_1 is used.
    if (params.input.toString().endsWith('.csv')) {
        Channel.fromPath( params.input, checkIfExists: true )
            .splitCsv( header: true, strip: true )
            .map{ row ->
                if (!row.sample)  { exit 1, "Samplesheet row is missing 'sample': ${row}" }
                if (!row.fastq_1) { exit 1, "Samplesheet row for '${row.sample}' is missing 'fastq_1'" }
                if (row.fastq_2) {
                    log.warn "Sample '${row.sample}': fastq_2 given but QuantSeq is processed single-end; using fastq_1 only"
                }
                def name = row.sample.toString().replaceAll(/[^A-Za-z0-9_.-]/, '_')
                [ [ id: name, sample: name, single_end: true ], file(row.fastq_1, checkIfExists: true) ]
            }
            .set{ ch_fastq }
    } else {
        Channel.fromPath( params.input, checkIfExists: true )
            .map{ path ->
                def name = path.getSimpleName()
                [ [ id: name, sample: name, single_end: true ], path ]
            }
            .set{ ch_fastq }
    }

    def fasta_path = params.fasta ?: WorkflowMain.getGenomeAttribute(params, 'fasta')
    def gtf_path   = params.gtf   ?: WorkflowMain.getGenomeAttribute(params, 'gtf')
    if (!fasta_path) { exit 1, "Required parameter not specified: --fasta (or --genome)" }
    if (!gtf_path)   { exit 1, "Required parameter not specified: --gtf" }

    // ==========
    // Genome preparation (skipped step-by-step when pre-built files are given,
    // e.g. from a Flow prepare_genome execution)
    // ==========

    PREPARE_GENOME(
        file(fasta_path, checkIfExists: true),
        file(gtf_path, checkIfExists: true),
        params.star_index ? file(params.star_index, checkIfExists: true) : null,
        params.fasta_fai  ? file(params.fasta_fai,  checkIfExists: true) : null
    )
    gtf_gunzip = PREPARE_GENOME.out.gtf
    fai        = PREPARE_GENOME.out.fai
    star_index = PREPARE_GENOME.out.star_index

    // ==========
    // Read processing and PAS discovery
    // ==========

    FASTQC(
        ch_fastq
    )

    CUTADAPT_ADAPTERS(
        ch_fastq
    )

    // Antisense QuantSeq REV reads (start with poly(T)) are turned into sense
    // reads ending in poly(A), which is what the rest of the pipeline expects.
    // Done after adapter trimming, since the adapter sits at the read's 3' end.
    // Read structure: UMI and inline bases at the read start, and antisense reads
    // (QuantSeq REV) that must be reverse-complemented. See README "Read structure".
    def umi_length = (params.umi_length ?: 0) as Integer
    def clip_5p    = (params.clip_5p ?: 0) as Integer
    def revcomp    = params.reverse_complement || params.pas_at_read_start
    if (revcomp || umi_length > 0 || clip_5p > 0) {
        PREPARE_READS(
            CUTADAPT_ADAPTERS.out.reads
        )
        ch_trimmed = PREPARE_READS.out.reads
    } else {
        ch_trimmed = CUTADAPT_ADAPTERS.out.reads
    }

    // PolyA sites: a supplied atlas (shared across runs), or called from this run's
    // pooled polyA reads
    if (params.polya_sites) {
        Channel.of( [ ['id': 'polya_atlas'], file(params.polya_sites, checkIfExists: true) ] )
            .set{ ch_polya_bed }
    } else {
        GET_POLYA_READS(
            ch_trimmed
        )

        STAR_ALIGN(
            GET_POLYA_READS.out.reads,
            star_index,
            gtf_gunzip,
            true,  // star_ignore_sjdbgtf - Required for the GTF to be used to detect splice junctions
            false, // seq_platform
            false  // seq_center
        )
        // With UMIs, PCR duplicates are removed before polyA sites are called
        if (umi_length > 0) {
            SAMTOOLS_INDEX_POLYA(
                STAR_ALIGN.out.bam_sorted
            )
            UMI_DEDUP_POLYA(
                STAR_ALIGN.out.bam_sorted.join(SAMTOOLS_INDEX_POLYA.out.bai)
            )
            ch_polya_bam = UMI_DEDUP_POLYA.out.bam
        } else {
            ch_polya_bam = STAR_ALIGN.out.bam_sorted
        }

        ch_polya_bam
            .map{ tuple -> tuple[1] }
            .collect()
            .map{ paths -> [['id': 'merged_polya'], paths] }
            .set{ collected_reads }

        POLYA_COVERAGE(
            collected_reads,
            gtf_gunzip,
            PREPARE_GENOME.out.fasta,
            fai
        )

        ch_polya_bed = POLYA_COVERAGE.out.polya_bed
    }

    // ==========
    // Per-sample PAS counts
    // ==========

    GENERATE_COUNT_TABLE(
        ch_trimmed,
        star_index,
        gtf_gunzip,
        fai,
        ch_polya_bed
    )

    // ==========
    // Per-sample QC summary (one table, metadata-schema column names, qc_pass)
    // ==========

    def by_sample = { ch -> ch.map{ meta, f -> [ meta.sample, f ] } }
    by_sample(CUTADAPT_ADAPTERS.out.log)
        .join( by_sample(GENERATE_COUNT_TABLE.out.log_final) )
        .join( by_sample(GENERATE_COUNT_TABLE.out.gene_counts) )
        .join( by_sample(GENERATE_COUNT_TABLE.out.counts) )
        .set{ ch_qc_rows }
    // UMI dedup logs give pct_duplication; without UMIs each row gets an empty list
    if (umi_length > 0) {
        ch_qc_rows = ch_qc_rows.join( by_sample(GENERATE_COUNT_TABLE.out.dedup_log) )
    } else {
        ch_qc_rows = ch_qc_rows.map{ row -> row + [ [] ] }
    }
    ch_qc_rows
        .toSortedList{ a, b -> a[0] <=> b[0] }
        .map{ rows -> [ rows.collect{ it[0] }, rows.collect{ it[1] }, rows.collect{ it[2] }, rows.collect{ it[3] }, rows.collect{ it[4] }, rows.collect{ it[5] }.flatten() ] }
        .set{ ch_qc_input }

    QC_SUMMARY(
        ch_qc_input,
        gtf_gunzip
    )

    // ==========
    // APA quantification across all samples
    // ==========

    if (!params.skip_apa) {
        GENERATE_COUNT_TABLE.out.counts
            .toSortedList{ a, b -> a[0].sample <=> b[0].sample }
            .map{ rows -> [ rows.collect{ it[0].sample }, rows.collect{ it[1] } ] }
            .set{ ch_apa_input }

        APA_QUANTIFY(
            ch_apa_input
        )
    }

}
