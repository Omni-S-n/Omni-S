/*
 * Omni-S Demo1 下游定量评估与四合一科研可视化模块
 */

process ANALYZE_AND_VISUALIZE {
    tag "${sample_id}"
    label 'visualize'

    publishDir "${params.outdir}/outputs/analysis",
        pattern: "metrics.json",
        mode: 'copy',
        overwrite: true

    publishDir "${params.outdir}/outputs/figures",
        pattern: "stinr_demo1_overview.png",
        mode: 'copy',
        overwrite: true

    input:
    tuple val(sample_id), path(stinr_out)

    output:
    tuple val(sample_id), path("metrics.json"), path("stinr_demo1_overview.png"), emit: results
    path "metrics.json", emit: metrics
    path "stinr_demo1_overview.png", emit: overview_png

    script:
    def gene_opt = params.plot_gene ? "--gene \"${params.plot_gene}\"" : ""
    """
    PROPORTIONS_OPT=""
    if [ -f "${stinr_out}/cell_proportions.csv" ]; then
        PROPORTIONS_OPT="--proportions ${stinr_out}/cell_proportions.csv"
    fi

    python "${params.repo_root}/components/analysis/evaluate_stinr.py" \\
        --input "${stinr_out}/reconstructed_expression.h5ad" \\
        --output metrics.json \\
        \${PROPORTIONS_OPT}

    python "${params.repo_root}/components/visualizations/plot_stinr_results.py" \\
        --input "${stinr_out}/reconstructed_expression.h5ad" \\
        --output stinr_demo1_overview.png \\
        --metrics metrics.json \\
        --slice-id "${params.plot_slice_id}" \\
        \${PROPORTIONS_OPT} \\
        ${gene_opt}
    """
}
