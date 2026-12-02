/*
 * Omni-S Demo1 数据校验与单细胞参考基因对齐模块
 */

process DATAPROCESS {
    tag "${sample_id}"
    label 'dataprocess'

    publishDir "${params.outdir}/intermediate/dataprocess", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(input_h5ad), path(sc_ref)

    output:
    tuple val(sample_id), path("aligned.h5ad"), emit: aligned_h5ad
    path "aligned_sc_reference.csv", optional: true, emit: aligned_ref_csv

    script:
    def has_sc_ref = sc_ref && sc_ref.toString().trim() != ""
    def sc_ref_opt = has_sc_ref ? "--sc-ref \"${sc_ref}\" --sc-ref-out aligned_sc_reference.csv" : ""
    """
    python "${params.repo_root}/components/dataprocess/validate_and_align.py" \\
        --input "${input_h5ad}" \\
        --output aligned.h5ad \\
        ${sc_ref_opt}
    """
}
