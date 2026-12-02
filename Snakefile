"""
DEGForge: RNA-seq differential expression pipeline
SRA -> fastp -> STAR -> featureCounts -> DESeq2 -> master table
"""
import csv

configfile: "config/config.yml"


def read_table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


# ---------------------------------------------------------------------------
# Samples and contrasts (single source of truth: config/samples.csv + contrasts.csv)
# ---------------------------------------------------------------------------
SAMPLE_TABLE = read_table(config["sample_table"])
SAMPLES = [r["sample"].strip() for r in SAMPLE_TABLE]
GROUP_OF = {r["sample"].strip(): r["group"].strip() for r in SAMPLE_TABLE}

if len(set(SAMPLES)) != len(SAMPLES):
    raise ValueError(f"Duplicate sample IDs in {config['sample_table']}")

unset = [s for s, g in GROUP_OF.items() if g in ("", "FILL_ME")]
if unset:
    raise ValueError(
        f"{len(unset)} sample(s) in {config['sample_table']} have no group "
        f"(first few: {unset[:3]}). Fill in the 'group' column."
    )

CONTRASTS = read_table(config["contrast_table"])
CONTRAST_DIRS = [f"{c['Contrast_ID'].strip()}_{c['Comparison'].strip()}" for c in CONTRASTS]
KNOWN_GROUPS = set(GROUP_OF.values())

for c in CONTRASTS:
    for col in ("Test_Group", "Reference_Group"):
        if c[col].strip() not in KNOWN_GROUPS:
            raise ValueError(
                f"Contrast {c['Contrast_ID']}: {col} '{c[col]}' is not a group in "
                f"{config['sample_table']} (groups: {sorted(KNOWN_GROUPS)})"
            )

# ---------------------------------------------------------------------------
# Output locations
# ---------------------------------------------------------------------------
OUT = config["output_dir"]
SRA = f"{OUT}/sra"
FASTP = f"{OUT}/fastp"
INDEX = f"{OUT}/index/star"
STAR = f"{OUT}/star"
COUNTS = f"{OUT}/counts"
DESEQ2 = f"{OUT}/deseq2"
DE = f"{DESEQ2}/differential_expression"
LOGS = f"{OUT}/logs"


# `rule all` must come BEFORE the includes, otherwise a plain `snakemake`
# call would pick the first included rule as the default target.
rule all:
    input:
        expand(f"{STAR}/{{id}}/Aligned.sortedByCoord.out.bam.bai", id=SAMPLES),
        f"{COUNTS}/gene_counts.txt",
        f"{DESEQ2}/DESeq2_summary_all_contrasts.csv",
        f"{DESEQ2}/DESeq2_master.csv",


include: "rules/get_reference.smk"
include: "rules/get_data.smk"
include: "rules/fastp.smk"
include: "rules/star.smk"
include: "rules/feature_counts.smk"
include: "rules/deseq2.smk"
