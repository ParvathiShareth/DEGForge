rule featurecounts:
    input:
        bams=expand(f"{STAR}/{{id}}/Aligned.sortedByCoord.out.bam", id=SAMPLES),
        gtf=config["annotation"]["gtf"],
    output:
        counts=f"{COUNTS}/gene_counts.txt",
    params:
        strand=config["featurecounts"]["strand"],
        feature=config["featurecounts"]["feature_type"],
        attribute=config["featurecounts"]["attribute"],
    conda:
        "../envs/featurecounts.yml"   # subread >= 2.0.2 (for --countReadPairs)
    threads: config["threads"]["featurecounts"]
    log:
        f"{LOGS}/featurecounts.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.counts}) $(dirname {log})
        featureCounts \
            -T {threads} \
            -p \
            --countReadPairs \
            -s {params.strand} \
            -t {params.feature} \
            -g {params.attribute} \
            -a {input.gtf} \
            -o {output.counts} \
            {input.bams} \
            > {log} 2>&1
        """
