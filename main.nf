#!/usr/bin/env nextflow

include { PSEUDOBULK_PREP } from './modules/pseudobulk'
include { PSEUDOBULK_DE   } from './modules/pseudobulk_de'
include { PATHWAY_GSEA    } from './modules/pathway_gsea'

workflow {
    if (params.help) {
        log.info """
        NeuroAtlas-DE — Hybrid Python (scverse) + R (DESeq2/edgeR/fgsea) snRNA-seq Pipeline
        Usage:
          nextflow run main.nf --input data/gse157827_annotated.h5ad --outdir results_nf
          nextflow run main.nf -profile test,local
        """.stripIndent()
        exit(0)
    }

    ch_h5ad = Channel.fromPath(params.input, checkIfExists: true)
    PSEUDOBULK_PREP(ch_h5ad)
    PSEUDOBULK_DE(PSEUDOBULK_PREP.out.pb_dir)
    PATHWAY_GSEA(PSEUDOBULK_DE.out.de_dir)
}
