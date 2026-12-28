process PSEUDOBULK_PREP {
    tag "pseudobulk"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path annotated_h5ad

    output:
    path "pseudobulk", emit: pb_dir

    script:
    """
    03_pseudobulk_prep.py \
        --in-h5ad ${annotated_h5ad} \
        --out-dir pseudobulk \
        --min-cells ${params.min_cells}
    """

    stub:
    """
    mkdir -p pseudobulk
    touch pseudobulk/pseudobulk_library_summary.csv
    """
}
