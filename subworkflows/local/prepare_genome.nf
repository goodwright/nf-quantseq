//
// Prepare the reference genome for nf-quantseq.
//
// Used two ways:
//   1. Inside the main QUANTSEQ workflow (builds anything that was not supplied).
//   2. On its own through wrappers/prepare_genome/main.nf, so Flow can run genome
//      preparation once per genome/annotation and feed the outputs into many
//      QuantSeq executions (Flow "prepares_genome" pipeline + "from_execution" inputs).
//
// Any pre-built input (STAR index, FASTA index) is used as-is and the matching
// build step is skipped.
//

include { GUNZIP as GUNZIP_FASTA } from '../../modules/nf-core/modules/gunzip/main.nf'
include { GUNZIP as GUNZIP_GTF   } from '../../modules/nf-core/modules/gunzip/main.nf'
include { SAMTOOLS_FAIDX         } from '../../modules/nf-core/modules/samtools/faidx/main.nf'
include { STAR_GENOMEGENERATE    } from '../../modules/nf-core/modules/star/genomegenerate/main.nf'

workflow PREPARE_GENOME {
    take:
    fasta      // file: genome FASTA (.fa/.fasta, optionally .gz)
    gtf        // file: genome annotation GTF/GFF3 (optionally .gz)
    star_index // file or null: pre-built STAR index directory
    fasta_fai  // file or null: pre-built samtools faidx index

    main:
    ch_versions = Channel.empty()

    //
    // Uncompress FASTA if required (STAR and faidx need plain text)
    //
    if (fasta.toString().endsWith('.gz')) {
        ch_fasta = GUNZIP_FASTA( Channel.of([ [id: 'fasta'], fasta ]) ).gunzip.map{ it[1] }.collect()
        ch_versions = ch_versions.mix(GUNZIP_FASTA.out.versions)
    } else {
        ch_fasta = Channel.value(fasta)
    }

    //
    // Uncompress GTF/GFF3 if required
    //
    if (gtf.toString().endsWith('.gz')) {
        ch_gtf = GUNZIP_GTF( Channel.of([ [id: 'gtf'], gtf ]) ).gunzip.map{ it[1] }.collect()
        ch_versions = ch_versions.mix(GUNZIP_GTF.out.versions)
    } else {
        ch_gtf = Channel.value(gtf)
    }

    //
    // FASTA index (chromosome sizes for bigWig conversion)
    //
    if (fasta_fai) {
        ch_fai = Channel.value(fasta_fai)
    } else {
        ch_fai = SAMTOOLS_FAIDX( ch_fasta.map{ [ [id: 'fasta'], it ] } ).fai.map{ it[1] }.collect()
        ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions)
    }

    //
    // STAR index
    //
    if (star_index) {
        ch_star_index = Channel.value(star_index)
    } else {
        ch_star_index = STAR_GENOMEGENERATE( ch_fasta, ch_gtf ).index.collect()
        ch_versions = ch_versions.mix(STAR_GENOMEGENERATE.out.versions)
    }

    emit:
    fasta      = ch_fasta      // value channel: path(fasta)
    gtf        = ch_gtf        // value channel: path(gtf)
    fai        = ch_fai        // value channel: path(fasta.fai)
    star_index = ch_star_index // value channel: path(star/)
    versions   = ch_versions   // channel: path(versions.yml)
}
