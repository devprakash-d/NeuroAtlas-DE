process PSEUDOBULK_DE {
    tag "deseq2_edger"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path pb_dir

    output:
    path "de", emit: de_dir

    script:
    """
    04_run_pseudobulk_de.R \
        --pb-dir ${pb_dir} \
        --out-dir de \
        --min-count ${params.min_count} \
        --min-donors ${params.min_donors}
    """

    stub:
    """
    mkdir -p de
    touch de/de_method_summary.csv
    """
}
