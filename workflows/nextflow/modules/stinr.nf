/*
 * Omni-S Demo1 STINR 算法执行模块（严格遵循双层包装链）
 * Nextflow Process -> Generic Runtime Wrapper (wrapper.py) -> Algorithm Wrapper (run.py)
 */

import groovy.json.JsonSlurper

process RUN_STINR {
    tag "${sample_id}"
    label 'stinr'

    maxRetries params.max_retries
    errorStrategy {
        def reportFile = task.workDir?.resolve('stinr_report.json')?.toFile()
        if (reportFile?.exists()) {
            try {
                def report = new JsonSlurper().parse(reportFile)
                if (report?.error?.retryable == false) {
                    return 'terminate'
                }
            } catch (Exception ignored) {
                // 报告尚未完整写入时回退至基于 attempt 的重试策略
            }
        }
        return (task.attempt <= params.max_retries) ? 'retry' : 'terminate'
    }

    publishDir "${params.outdir}/outputs/stinr",
        pattern: "stinr_out/*",
        mode: 'copy',
        overwrite: true,
        saveAs: { filename -> filename.replaceFirst(/^stinr_out\//, '') }

    publishDir "${params.outdir}/reports",
        pattern: "stinr_report.json",
        mode: 'copy',
        overwrite: true

    publishDir "${params.outdir}/logs/stinr",
        pattern: "logs/*",
        mode: 'copy',
        overwrite: true,
        saveAs: { filename -> filename.replaceFirst(/^logs\//, '') }

    input:
    tuple val(sample_id), path(aligned_h5ad)
    path aligned_ref_csv
    path config_yaml

    output:
    tuple val(sample_id), path("stinr_out"), emit: stinr_out_dir
    path "stinr_out/*", emit: stinr_outputs
    path "stinr_report.json", emit: report
    path "logs/*", emit: logs

    script:
    def has_ref = aligned_ref_csv && aligned_ref_csv.toString().trim() != ""
    def extra_args_opt = has_ref ? "--extra-args \"--sc-ref ${aligned_ref_csv}\"" : ""
    """
    python "${params.repo_root}/components/runtime/wrapper/wrapper.py" \\
        --run-id "${params.run_id}" \\
        --task-id "stinr_${sample_id}" \\
        --sample-id "${sample_id}" \\
        --algorithm-dir "${params.repo_root}/components/algorithms/stinr" \\
        --input "${aligned_h5ad}" \\
        --output-dir stinr_out \\
        --report-path stinr_report.json \\
        --log-dir logs \\
        --config "${config_yaml}" \\
        --attempt ${task.attempt} \\
        ${extra_args_opt}
    """
}
