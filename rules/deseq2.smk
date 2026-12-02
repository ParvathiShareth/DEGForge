# Differential expression with DESeq2, then merge all contrasts into one table.
rule deseq2:
    input:
        counts=f"{COUNTS}/gene_counts.txt",
        samples=config["sample_table"],
        contrasts=config["contrast_table"],
        script=f"{workflow.basedir}/scripts/deseq2_analysis.R",
    output:
        raw=f"{DESEQ2}/raw_count_matrix.csv",
        norm=f"{DESEQ2}/normalized_counts.csv",
        pca=f"{DESEQ2}/PCA_plot.png",
        heatmap=f"{DESEQ2}/sample_distance_heatmap.png",
        summary=f"{DESEQ2}/DESeq2_summary_all_contrasts.csv",
        results=expand(f"{DE}/{{d}}/all_results.csv", d=CONTRAST_DIRS),
    params:
        outdir=DESEQ2,
        padj=config["deseq2"]["padj"],
        lfc=config["deseq2"]["lfc"],
        min_count=config["deseq2"]["min_count"],
        min_samples=config["deseq2"]["min_samples"],
    conda:
        "../envs/deseq2.yml"
    threads: 1
    log:
        f"{LOGS}/deseq2.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        Rscript {input.script} \
            --counts {input.counts} \
            --samples {input.samples} \
            --contrasts {input.contrasts} \
            --outdir {params.outdir} \
            --padj {params.padj} \
            --lfc {params.lfc} \
            --min-count {params.min_count} \
            --min-samples {params.min_samples} \
            > {log} 2>&1
        """


rule deseq2_master:
    input:
        contrasts=config["contrast_table"],
        results=expand(f"{DE}/{{d}}/all_results.csv", d=CONTRAST_DIRS),
        script=f"{workflow.basedir}/scripts/create_DESeq2_master.py",
    output:
        master=f"{DESEQ2}/DESeq2_master.csv",
    params:
        de_dir=DE,
        padj=config["deseq2"]["padj"],
        lfc=config["deseq2"]["lfc"],
    conda:
        "../envs/python.yml"
    log:
        f"{LOGS}/deseq2_master.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        python {input.script} \
            --contrasts {input.contrasts} \
            --de-dir {params.de_dir} \
            --out {output.master} \
            --padj {params.padj} \
            --lfc {params.lfc} \
            > {log} 2>&1
        """
