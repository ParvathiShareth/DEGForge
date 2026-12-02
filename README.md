<div align="center">

# 🔥 DEGForge

### An end-to-end Snakemake pipeline for RNA-seq differential expression: SRA accessions in, DEG tables and plots out

*Built for plant transcriptomics. Works with any organism that has a reference FASTA and GTF.*

[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.0-039475?style=for-the-badge&logo=snakemake&logoColor=white)](https://snakemake.readthedocs.io)
[![Conda](https://img.shields.io/badge/conda-managed%20envs-44A833?style=for-the-badge&logo=anaconda&logoColor=white)](https://docs.conda.io)
[![R](https://img.shields.io/badge/R-DESeq2-276DC3?style=for-the-badge&logo=r&logoColor=white)](https://bioconductor.org/packages/DESeq2)
[![Python](https://img.shields.io/badge/python-3.10%2B-3776AB?style=for-the-badge&logo=python&logoColor=white)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow?style=for-the-badge)](LICENSE)

[![SRA Toolkit](https://img.shields.io/badge/data-SRA%20Toolkit-lightgrey?style=flat-square)](https://github.com/ncbi/sra-tools)
[![fastp](https://img.shields.io/badge/QC-fastp-orange?style=flat-square)](https://github.com/OpenGene/fastp)
[![STAR](https://img.shields.io/badge/aligner-STAR-blue?style=flat-square)](https://github.com/alexdobin/STAR)
[![featureCounts](https://img.shields.io/badge/quantification-featureCounts-purple?style=flat-square)](https://subread.sourceforge.net)
[![DESeq2](https://img.shields.io/badge/DE-DESeq2-red?style=flat-square)](https://bioconductor.org/packages/DESeq2)
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20WSL2-0078D4?style=flat-square&logo=linux&logoColor=white)](#-requirements)
[![Organism](https://img.shields.io/badge/example-Zingiber%20officinale-2e8b57?style=flat-square)](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_018446385.1/)

![Last commit](https://img.shields.io/github/last-commit/ParvathiShareth/DEGForge?style=flat-square)
![Repo size](https://img.shields.io/github/repo-size/ParvathiShareth/DEGForge?style=flat-square)
![Issues](https://img.shields.io/github/issues/ParvathiShareth/DEGForge?style=flat-square)
![Stars](https://img.shields.io/github/stars/ParvathiShareth/DEGForge?style=flat-square)

</div>

---

## 📑 Table of contents

- [Overview](#-overview)
- [Workflow](#-workflow)
- [Features](#-features)
- [Repository structure](#-repository-structure)
- [Requirements](#-requirements)
- [Quick start](#-quick-start)
- [Configuration](#%EF%B8%8F-configuration)
- [Running the pipeline](#-running-the-pipeline)
- [Outputs](#-outputs)
- [Example results](#%EF%B8%8F-example-results)
- [Using your own dataset](#-using-your-own-dataset)
- [Tools](#-tools)
- [Troubleshooting](#-troubleshooting)
- [Citation](#-citation)
- [License and author](#-license-and-author)

---

## 🔍 Overview

**DEGForge** takes a list of SRA run accessions, a sample sheet and a contrast table, and runs a complete bulk RNA-seq differential expression analysis: download, trimming, alignment, counting, DESeq2 statistics, PCA, volcano plots and a merged results table for every comparison.

It was developed for **ginger (*Zingiber officinale*)** transcriptome data on the NCBI RefSeq assembly `GCF_018446385.1` (Zo_v1.1). The experimental design is not hard-coded: samples, groups and comparisons all come from two small CSV files, so the same pipeline works for tissues, developmental stages, treatments or any other design.

Every step runs in its own conda environment for reproducibility.

---

## 🗺️ Workflow

```mermaid
flowchart LR
    A[("samples.csv<br/>contrasts.csv")] --> B["get_data<br/>prefetch + fasterq-dump"]
    B --> C["fastp<br/>trimming + QC"]
    R[("Reference<br/>FASTA + GTF")] --> D["star_index"]
    C --> E["star_alignment<br/>sorted BAM + index"]
    D --> E
    E --> F["featureCounts<br/>gene counts"]
    F --> G["deseq2<br/>PCA, DEGs, volcano plots"]
    A --> G
    G --> H["deseq2_master<br/>merged results table"]
    H --> I[/"DESeq2_master.csv"/]

    style A fill:#e8f5e9,stroke:#2e7d32
    style R fill:#e8f5e9,stroke:#2e7d32
    style G fill:#f3e5f5,stroke:#7b1fa2
    style I fill:#fff3e0,stroke:#ef6c00
```

| Step | Rule | Tool | Output |
|------|------|------|--------|
| 0 | `get_reference` | wget | reference FASTA and GTF (only if missing) |
| 1 | `get_data` | SRA Toolkit | paired-end `.fastq.gz` (temporary) |
| 2 | `fastp` | fastp | trimmed reads, HTML and JSON QC |
| 3 | `star_index` | STAR | genome index with splice junctions |
| 4 | `star_alignment` | STAR + samtools | sorted BAM, BAI, per-gene counts, unmapped reads |
| 5 | `featurecounts` | Subread | `gene_counts.txt` |
| 6 | `deseq2` | DESeq2 | normalised counts, PCA, heatmap, per-contrast DEGs and volcano plots |
| 7 | `deseq2_master` | Python | `DESeq2_master.csv` with all contrasts merged |

---

## ✨ Features

- 🔁 **One command** from accession numbers to differentially expressed genes
- 🧪 **Design-agnostic**: groups and comparisons come from `config/samples.csv` and `config/contrasts.csv`
- 📦 **Reproducible**: one conda environment per tool in `envs/`
- 🧩 **Modular**: one rule file per step in `rules/`
- ✅ **Fail-fast validation**: missing groups, duplicate samples or unknown contrast groups stop the run before any job starts
- 📊 **Publication-style plots**: PCA, sample distance heatmap and a volcano plot per contrast (PNG and PDF)
- 🧹 **Disk-friendly**: raw SRA downloads are temporary
- 📝 **Per-sample logs** for every step under `logs/`

---

## 📂 Repository structure

```text
DEGForge/
├── Snakefile                    # Workflow entry point
├── config/
│   ├── config.example.yml       # Copy to config.yml (git-ignored)
│   ├── samples.csv              # sample,group
│   └── contrasts.csv            # Contrast_ID,Comparison,Test_Group,Reference_Group
├── rules/
│   ├── get_reference.smk        # Reference download
│   ├── get_data.smk             # SRA download
│   ├── fastp.smk                # Trimming and QC
│   ├── star.smk                 # STAR index + alignment
│   ├── feature_counts.smk       # Gene-level counting
│   └── deseq2.smk               # DESeq2 + master table
├── scripts/
│   ├── deseq2_analysis.R        # Differential expression, plots
│   └── create_DESeq2_master.py  # Merge per-contrast results
├── envs/                        # Conda environments (one per tool)
├── example_results/             # Example counts and figures (ginger tissue dataset)
├── LICENSE
└── README.md
```

Large outputs go to `output_dir` from the config, which should point **outside** the repository.

---

## 🧰 Requirements

| Requirement | Notes |
|-------------|-------|
| OS | Linux, or Windows via WSL2 |
| Conda / Mamba | Miniconda, Miniforge or Anaconda |
| Snakemake | 7.0 or newer |
| RAM | ~32 GB or more recommended for the STAR index of a large plant genome |
| Disk | Several hundred GB for FASTQ and BAM files, depending on sample count |
| Reads | Paired-end (featureCounts runs in paired-end mode) |

---

## 🚀 Quick start

```bash
# 1. Clone
git clone https://github.com/ParvathiShareth/DEGForge.git
cd DEGForge

# 2. Create the Snakemake environment
conda create -n degforge -c conda-forge -c bioconda snakemake
conda activate degforge

# 3. Configure
cp config/config.example.yml config/config.yml
nano config/config.yml          # set output_dir (and threads, RAM limits)

# 4. Describe your experiment
nano config/samples.csv         # one row per SRA run, with its group
nano config/contrasts.csv       # comparisons to test

# 5. Dry run, then run
snakemake -n
snakemake --use-conda --cores 8
```

The reference genome and annotation are downloaded automatically on the first run if they are not already in `data/reference/`.

---

## ⚙️ Configuration

### `config/samples.csv`

```csv
sample,group
SRR12329092,Skin
SRR12329093,Skin
SRR12329094,Heart
...
```

Every group needs **at least 2 samples**. Group names are free text; use the same spelling in the contrast table.

### `config/contrasts.csv`

```csv
Contrast_ID,Comparison,Test_Group,Reference_Group
RT_C01,Skin_vs_Rhizome,Skin,Rhizome
RT_C02,Heart_vs_Rhizome,Heart,Rhizome
```

A positive log2 fold change means higher expression in `Test_Group` than in `Reference_Group`.

### `config/config.yml` (main settings)

```yaml
output_dir: "/path/to/large/disk/degforge_results"

star:
  sjdbOverhang: 149            # read length - 1
  limitGenomeGenerateRAM: 24000000000
  limitBAMsortRAM: 8000000000

featurecounts:
  strand: 0                    # 0 unstranded, 1 forward, 2 reverse

deseq2:
  padj: 0.05
  lfc: 1
  min_count: 10
  min_samples: 3               # set to the smallest group size
```

> **Strandedness:** `strand: 0` assumes an unstranded library. Check STAR's `ReadsPerGene.out.tab` (columns 2, 3 and 4 give unstranded, forward and reverse counts) to confirm.

---

## ▶️ Running the pipeline

```bash
snakemake -n                                   # preview jobs
snakemake --use-conda --cores 8                # run everything
snakemake --use-conda --cores 8 --rerun-incomplete   # resume after a failure
snakemake --dag | dot -Tpng > dag.png          # draw the job graph

# Only produce the count matrix
snakemake --use-conda --cores 8 <output_dir>/counts/gene_counts.txt
```

> STAR needs a lot of memory. If jobs are killed, lower `--cores` or the per-job `threads` so fewer alignments run at once.

---

## 📤 Outputs

```text
<output_dir>/
├── sra/                                   # raw FASTQ (temporary)
├── fastp/                                 # trimmed reads
├── index/star/                            # STAR genome index
├── star/<SRR_ID>/                         # BAM, BAI, ReadsPerGene.out.tab, Log.final.out
├── counts/
│   └── gene_counts.txt                    # featureCounts matrix
├── deseq2/
│   ├── raw_count_matrix.csv
│   ├── normalized_counts.csv
│   ├── PCA_plot.png / .pdf
│   ├── sample_distance_heatmap.png / .pdf
│   ├── DESeq2_summary_all_contrasts.csv   # DEG counts per contrast
│   ├── DESeq2_master.csv                  # ⭐ every gene x every contrast
│   ├── DESeq2_dds_object.rds
│   └── differential_expression/
│       └── <Contrast_ID>_<Comparison>/
│           ├── all_results.csv
│           ├── DEGs.csv
│           ├── upregulated.csv
│           ├── downregulated.csv
│           ├── summary.csv
│           └── volcano.png / .pdf
└── logs/                                  # per-step logs and fastp reports
```

**`DESeq2_master.csv`** columns: `Contrast_ID, Comparison, Test_Group, Reference_Group, Gene_ID, BaseMean, log2FoldChange, SE, Stat, PValue, Padj, Regulation`.
A gene is **Upregulated** or **Downregulated** when `Padj < 0.05` and `|log2FoldChange| >= 1` (adjustable in the config), otherwise **Not significant**.

---

## 🖼️ Example results

Results from the ginger tissue dataset used to develop DEGForge: 23 RNA-seq samples from five tissues (Rhizome, Skin, Heart, UpwardTip, LateralTip) and 10 pairwise comparisons.

### Sample quality control

<table>
<tr>
<td align="center"><img src="example_results/figures/PCA_plot.jpg" width="420"><br><sub>PCA of VST-normalised counts</sub></td>
<td align="center"><img src="example_results/figures/sample_distance_heatmap.jpg" width="420"><br><sub>Sample distance heatmap</sub></td>
</tr>
</table>

### Volcano plots

<details open>
<summary>All 10 comparisons (click to collapse)</summary>
<br>

<table>
<tr><td align="center"><img src="example_results/figures/volcano/Skin_vs_Rhizome_volcano.jpg" width="380"><br><sub>Skin vs Rhizome</sub></td><td align="center"><img src="example_results/figures/volcano/Heart_vs_Rhizome_volcano.jpg" width="380"><br><sub>Heart vs Rhizome</sub></td></tr>
<tr><td align="center"><img src="example_results/figures/volcano/UpwardTip_vs_Rhizome_volcano.jpg" width="380"><br><sub>UpwardTip vs Rhizome</sub></td><td align="center"><img src="example_results/figures/volcano/LateralTip_vs_Rhizome_volcano.jpg" width="380"><br><sub>LateralTip vs Rhizome</sub></td></tr>
<tr><td align="center"><img src="example_results/figures/volcano/Heart_vs_Skin_volcano.jpg" width="380"><br><sub>Heart vs Skin</sub></td><td align="center"><img src="example_results/figures/volcano/UpwardTip_vs_Skin_volcano.jpg" width="380"><br><sub>UpwardTip vs Skin</sub></td></tr>
<tr><td align="center"><img src="example_results/figures/volcano/LateralTip_vs_Skin_volcano.jpg" width="380"><br><sub>LateralTip vs Skin</sub></td><td align="center"><img src="example_results/figures/volcano/Heart_vs_UpwardTip_volcano.jpg" width="380"><br><sub>Heart vs UpwardTip</sub></td></tr>
<tr><td align="center"><img src="example_results/figures/volcano/Heart_vs_LateralTip_volcano.jpg" width="380"><br><sub>Heart vs LateralTip</sub></td><td align="center"><img src="example_results/figures/volcano/UpwardTip_vs_LateralTip_volcano.jpg" width="380"><br><sub>UpwardTip vs LateralTip</sub></td></tr>
</table>

</details>

### Files

| File | Description |
|------|-------------|
| [`example_results/counts/gene_counts.txt`](example_results/counts/gene_counts.txt) | featureCounts gene-level count matrix for all 23 samples |
| [`example_results/counts/gene_counts.txt.summary`](example_results/counts/gene_counts.txt.summary) | featureCounts assignment summary per sample |
| [`example_results/figures/`](example_results/figures) | PCA, sample distance heatmap and volcano plots |

---

## 🧬 Using your own dataset

1. Put your SRA accessions and groups in `config/samples.csv`.
2. Define your comparisons in `config/contrasts.csv`.
3. Point the `reference` and `annotation` entries in `config/config.yml` at your organism's FASTA, GTF and download URLs.
4. Set `sjdbOverhang` to your read length minus 1.

---

## 🛠️ Tools

| Tool | Purpose | Link |
|------|---------|------|
| SRA Toolkit | Download reads from NCBI SRA | [GitHub](https://github.com/ncbi/sra-tools) |
| fastp | Adapter trimming, quality filtering, QC reports | [GitHub](https://github.com/OpenGene/fastp) |
| STAR | Splice-aware RNA-seq alignment | [GitHub](https://github.com/alexdobin/STAR) |
| samtools | BAM indexing | [Site](https://www.htslib.org) |
| Subread (featureCounts) | Gene-level read counting | [Site](https://subread.sourceforge.net) |
| DESeq2 | Differential expression | [Bioconductor](https://bioconductor.org/packages/DESeq2) |
| Snakemake | Workflow management | [Docs](https://snakemake.readthedocs.io) |

Environment definitions are in `envs/`.

---

## 🩺 Troubleshooting

| Problem | Likely cause and fix |
|---------|----------------------|
| `ValueError: ... have no group` | `config/samples.csv` still contains the `FILL_ME` placeholders |
| `Contrast ...: Test_Group '...' is not a group` | Group spelling differs between `samples.csv` and `contrasts.csv` |
| R error: `Sample names in the count matrix do not match the sample table` | The samples in `samples.csv` differ from the BAM files that were counted; re-run featureCounts after changing the sample list |
| STAR index step is killed | Not enough RAM; use a larger machine or adjust `limitGenomeGenerateRAM` |
| Low assigned-reads percentage in featureCounts | Wrong strandedness, or GTF and FASTA from different assemblies |
| `prefetch` or `fasterq-dump` fails | Network interruption; re-run, Snakemake resumes from the failed job |
| `conda` directive ignored | Missing `--use-conda` flag |

---

## 📚 Citation

If you use DEGForge, please cite the underlying tools:

- Dobin A, *et al.* STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* 2013.
- Chen S, *et al.* fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 2018.
- Liao Y, Smyth GK, Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* 2014.
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 2014.
- Mölder F, *et al.* Sustainable data analysis with Snakemake. *F1000Research* 2021.

---

## 📄 License and author

Released under the [MIT License](LICENSE).

**Parvathi** · M.Sc. Bioinformatics · plant genomics and computational biology
GitHub: [@ParvathiShareth](https://github.com/ParvathiShareth)

<div align="center">

⭐ If this pipeline helped your work, consider starring the repo.

</div>
