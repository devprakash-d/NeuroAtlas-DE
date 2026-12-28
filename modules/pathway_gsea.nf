process PATHWAY_GSEA {
    tag "fgsea_hallmark"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path de_dir

    output:
    path "interpretation", emit: interp_dir

    script:
    """
    05_pathway_enrichment.R \
        --de-dir ${de_dir} \
        --out-dir interpretation
    """

    stub:
    """
    mkdir -p interpretation
    touch interpretation/gsea_hallmark_all_lineages.csv
    """
}
