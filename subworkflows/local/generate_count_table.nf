include { CUTADAPT } from '../../modules/nf-core/modules/cutadapt/main.nf'
include { STAR_ALIGN } from '../../modules/nf-core/modules/star/align/main.nf'
include { SAMTOOLS_INDEX } from '../../modules/nf-core/modules/samtools/index/main.nf'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_DEDUP } from '../../modules/nf-core/modules/samtools/index/main.nf'
include { UMI_DEDUP } from '../../modules/local/umi_dedup.nf'
include { STAR_INPUTALIGNMENTSFROMBAM } from '../../modules/local/star_inputalignmentsfrombam.nf'
include {
    BEDTOOLS_SORT as BEDTOOLS_SORT_POS;
    BEDTOOLS_SORT as BEDTOOLS_SORT_NEG
} from '../../modules/nf-core/modules/bedtools/sort/main.nf'
include {
    UCSC_BEDGRAPHTOBIGWIG as UCSC_BEDGRAPHTOBIGWIG_POS;
    UCSC_BEDGRAPHTOBIGWIG as UCSC_BEDGRAPHTOBIGWIG_NEG
} from '../../modules/nf-core/modules/ucsc/bedgraphtobigwig/main.nf'
include { BEDTOOLS_BAMTOBED } from '../../modules/nf-core/modules/bedtools/bamtobed/main.nf'
include { COUNT_PAS_READS } from '../../modules/local/count_pas_reads.nf'
include { AWK as BEDGRAPHCONVERT_AWK } from '../../modules/local/awk.nf'

workflow GENERATE_COUNT_TABLE {
    take:
    reads
    star_index
    gtf
    fai
    polya_bed

    main:

    reads
        .map{ tuple ->
            def new_meta = tuple[0].clone()
            new_meta["id"] += ".polya_trimmed"
            [new_meta, tuple[1]]
        }
        .set{ ch_cutadapt_input }

    CUTADAPT(
        ch_cutadapt_input
    )

    STAR_ALIGN(
        CUTADAPT.out.reads,
        star_index,
        gtf,
        true,  // star_ignore_sjdbgtf - Required for the GTF to be used to detect splice junctions
        false, // seq_platform
        false  // seq_center
    )

    SAMTOOLS_INDEX(
        STAR_ALIGN.out.bam_sorted
    )

    // With UMIs, PCR duplicates are removed before coverage and PAS counts
    // (STAR's ReadsPerGene gene counts are made during alignment and keep them)
    if (((params.umi_length ?: 0) as Integer) > 0) {
        UMI_DEDUP(
            STAR_ALIGN.out.bam_sorted.join(SAMTOOLS_INDEX.out.bai)
        )
        SAMTOOLS_INDEX_DEDUP(
            UMI_DEDUP.out.bam
        )
        ch_bam = UMI_DEDUP.out.bam
        ch_bai = SAMTOOLS_INDEX_DEDUP.out.bai
        ch_dedup_log = UMI_DEDUP.out.log
    } else {
        ch_bam = STAR_ALIGN.out.bam_sorted
        ch_bai = SAMTOOLS_INDEX.out.bai
        ch_dedup_log = Channel.empty()
    }

    STAR_INPUTALIGNMENTSFROMBAM(
        ch_bam
    )

    STAR_INPUTALIGNMENTSFROMBAM.out.unique_coverage_pos
        .map{ tuple ->
            def new_meta = tuple[0].clone()
            new_meta["id"] += "_pos"
            [new_meta, tuple[1]] 
        }
        .set{ bedgraph_pos }

    STAR_INPUTALIGNMENTSFROMBAM.out.unique_coverage_neg
        .map{ tuple ->
            def new_meta = tuple[0].clone()
            new_meta["id"] += "_neg"
            [new_meta, tuple[1]] 
        }
        .set{ bedgraph_neg }

    BEDTOOLS_SORT_POS(
        bedgraph_pos,
        "sorted.bedgraph"
    )

    BEDTOOLS_SORT_NEG(
        bedgraph_neg,
        "sorted.bedgraph"
    )

    UCSC_BEDGRAPHTOBIGWIG_POS(
        BEDTOOLS_SORT_POS.out.sorted,
        fai.collect()
    )

    UCSC_BEDGRAPHTOBIGWIG_NEG(
        BEDTOOLS_SORT_NEG.out.sorted,
        fai.collect()
    )

    // Create count table

    BEDTOOLS_BAMTOBED(
        ch_bam
    )

    // Each read counted once, at its 3' end, at the nearest site (bin/count_pas_reads.py)
    COUNT_PAS_READS(
        polya_bed.collect(),
        BEDTOOLS_BAMTOBED.out.bed
    )

    BEDGRAPHCONVERT_AWK(
        COUNT_PAS_READS.out.overlap,
        // Split on tabs only: gene_name (column 8) is empty for genes without a name,
        // and awk's default whitespace splitting would shift the count out of $10
        'BEGIN{{FS=OFS="\t"}}{{if($6 == "+") {{print $1, $2, $3, $10}} else {{print $1, $2, $3, -$10}}}}',
        '| sort -k1,1 -k2,2n'
    )

    emit:
    bam      = ch_bam
    bai      = ch_bai
    log_final   = STAR_ALIGN.out.log_final                                          // channel: [ val(meta), path(Log.final.out) ]
    gene_counts = STAR_ALIGN.out.tab.map{ meta, files ->
        [ meta, (files instanceof List ? files : [files]).find{ it.name.endsWith('ReadsPerGene.out.tab') } ]
    }                                                                               // channel: [ val(meta), path(ReadsPerGene.out.tab) ]
    dedup_log = ch_dedup_log                   // channel: [ val(meta), path(umi_tools dedup log) ], UMIs only
    counts   = COUNT_PAS_READS.out.overlap     // channel: [ val(meta), path(PAS counts bed) ]
    bedgraph = BEDGRAPHCONVERT_AWK.out.file    // channel: [ val(meta), path(signed counts bedgraph) ]
}
