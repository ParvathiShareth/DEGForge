# Download reads from NCBI SRA (paired-end), gzip them, and mark as temporary.
rule get_data:
    output:
        r1=temp(f"{SRA}/{{id}}_1.fastq.gz"),
        r2=temp(f"{SRA}/{{id}}_2.fastq.gz"),
    conda:
        "../envs/get_data.yml"
    threads: config["threads"]["get_data"]
    params:
        outdir=SRA,
        prefetch_dir=f"{SRA}/prefetch",
        tmp_dir=lambda wc: f"{SRA}/tmp_{wc.id}",
    log:
        f"{LOGS}/get_data/{{id}}.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir} {params.prefetch_dir} {params.tmp_dir} $(dirname {log})
        exec > {log} 2>&1

        prefetch {wildcards.id} --output-directory {params.prefetch_dir} --max-size 100G
        fasterq-dump {params.prefetch_dir}/{wildcards.id}/{wildcards.id}.sra \
            --outdir {params.outdir} \
            --temp {params.tmp_dir} \
            --split-files \
            --threads {threads}
        gzip -f {params.outdir}/{wildcards.id}_1.fastq {params.outdir}/{wildcards.id}_2.fastq
        rm -rf {params.prefetch_dir}/{wildcards.id} {params.tmp_dir}
        """
