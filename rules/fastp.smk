# Adapter trimming and quality filtering. Reads come from get_data.
rule fastp:
    input:
        r1=f"{SRA}/{{id}}_1.fastq.gz",
        r2=f"{SRA}/{{id}}_2.fastq.gz",
    output:
        r1=f"{FASTP}/{{id}}_1.clean.fastq.gz",
        r2=f"{FASTP}/{{id}}_2.clean.fastq.gz",
        html=f"{LOGS}/fastp/{{id}}.html",
        json=f"{LOGS}/fastp/{{id}}.json",
    log:
        f"{LOGS}/fastp/{{id}}.log",
    conda:
        "../envs/fastp.yml"
    threads: config["threads"]["fastp"]
    params:
        min_length=config["fastp"]["min_length"],
    shell:
        r"""
        set -euo pipefail
        fastp \
            -i {input.r1} \
            -I {input.r2} \
            -o {output.r1} \
            -O {output.r2} \
            --length_required {params.min_length} \
            --detect_adapter_for_pe \
            --thread {threads} \
            --html {output.html} \
            --json {output.json} \
            > {log} 2>&1
        """
