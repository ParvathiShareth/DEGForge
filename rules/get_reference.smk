# Downloads the reference FASTA and GTF only if they are not already present.
rule get_reference:
    output:
        fasta=config["reference"]["fasta"],
        gtf=config["annotation"]["gtf"],
    params:
        fasta_url=config["reference"]["fasta_url"],
        gtf_url=config["annotation"]["gtf_url"],
    log:
        f"{LOGS}/get_reference.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.fasta}) $(dirname {log})
        exec > {log} 2>&1
        wget -q -O - {params.fasta_url} | gunzip -c > {output.fasta}
        wget -q -O - {params.gtf_url}   | gunzip -c > {output.gtf}
        """
