// Runs COUNT_PAS_READS on its own with the pipeline's config (ext.args from
// conf/modules.config), so CI checks that clusterdist and count_downstream reach the script.
// Run from this folder after make_data.py and with ../../bin copied to ./bin (CI does both):
//   nextflow run main.nf -c ../../nextflow.config -c test.config -profile docker
nextflow.enable.dsl=2

include { COUNT_PAS_READS } from '../../modules/local/count_pas_reads.nf'

workflow {
    COUNT_PAS_READS(
        Channel.of([[id: 'polya_atlas'], file(params.test_sites)]),
        Channel.of([[id: 'S1.polya_trimmed'], file(params.test_reads)])
    )
}
