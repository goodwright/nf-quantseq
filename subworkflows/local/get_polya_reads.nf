include { CUTADAPT_UNTRIMMED } from '../../modules/local/cutadapt_untrimmed.nf'
include { CUTADAPT } from '../../modules/nf-core/modules/cutadapt/main.nf'

workflow GET_POLYA_READS {
    take:
    reads

    main:
    // Reads that start at the polyA site (QuantSeq REV with the custom sequencing
    // primer) carry no tail: after reverse-complementing every read ends at the site.
    // Otherwise only reads that end in poly(A) mark a site.
    if (params.pas_at_read_start) {
        ch_polya = reads
    } else {
        CUTADAPT_UNTRIMMED(
            reads
        )
        ch_polya = CUTADAPT_UNTRIMMED.out.reads
    }

    CUTADAPT(
        ch_polya
    )

    emit:
    reads = CUTADAPT.out.reads
}
