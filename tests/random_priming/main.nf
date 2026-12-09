// Runs the RANDOM_PRIMING module on its own with the pipeline's config (ext.args
// from conf/modules.config), so CI checks that --cluster_method reaches the script.
// Run from this folder after make_data.py and with ../../bin copied to ./bin (CI does both):
//   nextflow run main.nf -c ../../nextflow.config -c test.config -profile docker --cluster_method nms
nextflow.enable.dsl=2

include { RANDOM_PRIMING } from '../../modules/local/random_priming.nf'

workflow {
    def meta = [id: 'merged_polya']
    RANDOM_PRIMING(
        Channel.of([meta, file(params.pos_bedgraph)]),
        Channel.of([meta, file(params.neg_bedgraph)]),
        file(params.test_fasta),
        file(params.test_fasta_fai)
    )
}
