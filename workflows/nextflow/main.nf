#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Omni-S Demo1 空间组学工作流主入口
 * 编排链路：DATAPROCESS -> RUN_STINR -> ANALYZE_AND_VISUALIZE
 */

import groovy.json.JsonOutput

include { DATAPROCESS           } from './modules/dataprocess'
include { RUN_STINR             } from './modules/stinr'
include { ANALYZE_AND_VISUALIZE } from './modules/visualize'

workflow {
    if (!params.input_h5ad) {
        error "Missing required parameter: --input_h5ad"
    }
    if (!params.stinr_config) {
        error "Missing required parameter: --stinr_config"
    }

    log.info """
    ========================================
    Omni-S Spatial Omics Workflow (Demo1)
    run_id       : ${params.run_id}
    dataset_id   : ${params.dataset_id}
    sample_id    : ${params.sample_id}
    repo_root    : ${params.repo_root}
    input_h5ad   : ${params.input_h5ad}
    sc_ref       : ${params.sc_ref ?: '(none - skip deconvolution)'}
    stinr_config : ${params.stinr_config}
    outdir       : ${params.outdir}
    profile      : ${workflow.profile}
    container    : ${workflow.containerEngine ? params.stinr_image : 'disabled (local)'}
    resume       : ${workflow.resume}
    ========================================
    """.stripIndent()

    def input_file   = file(params.input_h5ad, checkIfExists: true)
    def config_file  = file(params.stinr_config, checkIfExists: true)
    def sc_ref_input = params.sc_ref ? file(params.sc_ref, checkIfExists: true) : []

    ch_input  = Channel.of(tuple(params.sample_id, input_file, sc_ref_input))
    ch_config = Channel.value(config_file)

    DATAPROCESS(ch_input)

    ch_aligned_ref = DATAPROCESS.out.aligned_ref_csv.ifEmpty([])
    RUN_STINR(DATAPROCESS.out.aligned_h5ad, ch_aligned_ref, ch_config)

    ANALYZE_AND_VISUALIZE(RUN_STINR.out.stinr_out_dir)
}

workflow.onComplete {
    def outDir = file(params.outdir)
    outDir.mkdirs()

    def metadata = [
        run_id         : params.run_id,
        dataset_id     : params.dataset_id,
        sample_id      : params.sample_id,
        workflow       : 'demo1_stinr',
        algorithm      : 'stinr',
        container_image: workflow.containerEngine ? params.stinr_image : null,
        profile        : workflow.profile,
        resume         : workflow.resume,
        status         : workflow.success ? 'completed' : 'failed',
        started_at     : workflow.start?.toString(),
        finished_at    : workflow.complete?.toString(),
        duration       : workflow.duration?.toString()
    ]

    def metaFile = outDir.resolve('metadata.json').toFile()
    metaFile.text = JsonOutput.prettyPrint(JsonOutput.toJson(metadata)) + '\n'

    log.info """
    ========================================
    Omni-S Demo1 Workflow Finished
    status   : ${workflow.success ? 'SUCCESS' : 'FAILED'}
    duration : ${workflow.duration}
    outdir   : ${params.outdir}
    metadata : ${metaFile}
    ========================================
    """.stripIndent()
}
