rule star_index:
    input:
        fasta=config["reference"]["fasta"],
        gtf=config["annotation"]["gtf"],
    output:
        sa=f"{INDEX}/SAindex",
    params:
        index_dir=INDEX,
        sjdb=config["star"]["sjdbOverhang"],
        ram=config["star"]["limitGenomeGenerateRAM"],
    threads: config["threads"]["star_index"]
    conda:
        "../envs/star.yml"
    log:
        f"{LOGS}/star_index.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.index_dir} $(dirname {log})
        STAR \
            --runMode genomeGenerate \
            --genomeDir {params.index_dir} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.sjdb} \
            --limitGenomeGenerateRAM {params.ram} \
            --runThreadN {threads} \
            --outFileNamePrefix {params.index_dir}/ \
            > {log} 2>&1
        """


rule star_alignment:
    input:
        r1=f"{FASTP}/{{id}}_1.clean.fastq.gz",
        r2=f"{FASTP}/{{id}}_2.clean.fastq.gz",
        index=f"{INDEX}/SAindex",
    output:
        bam=f"{STAR}/{{id}}/Aligned.sortedByCoord.out.bam",
        bai=f"{STAR}/{{id}}/Aligned.sortedByCoord.out.bam.bai",
        unmapped1=f"{STAR}/{{id}}/Unmapped.out.mate1",
        unmapped2=f"{STAR}/{{id}}/Unmapped.out.mate2",
        genecounts=f"{STAR}/{{id}}/ReadsPerGene.out.tab",
        final_log=f"{STAR}/{{id}}/Log.final.out",
    conda:
        "../envs/star.yml"   # must provide both STAR and samtools
    threads: config["threads"]["star_align"]
    params:
        outdir=f"{STAR}/{{id}}",
        index_dir=INDEX,
        sort_ram=config["star"]["limitBAMsortRAM"],
    log:
        f"{LOGS}/star/{{id}}.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir} $(dirname {log})
        exec > {log} 2>&1

        STAR \
            --runThreadN {threads} \
            --genomeDir {params.index_dir} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --outFileNamePrefix {params.outdir}/ \
            --outSAMtype BAM SortedByCoordinate \
            --limitBAMsortRAM {params.sort_ram} \
            --outReadsUnmapped Fastx \
            --outSAMstrandField intronMotif \
            --quantMode GeneCounts \
            --outSAMattrRGline ID:{wildcards.id} SM:{wildcards.id} PL:ILLUMINA

        samtools index -@ {threads} {output.bam}
        """
