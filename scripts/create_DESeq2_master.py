#!/usr/bin/env python3
"""
DEGForge: merge the per-contrast DESeq2 results into one master table.

Reads  <de-dir>/<Contrast_ID>_<Comparison>/all_results.csv  for every row of the
contrast table (written by scripts/deseq2_analysis.R) and writes a single CSV
with the contrast metadata and a Regulation label per gene.

Example:
    python create_DESeq2_master.py \
        --contrasts config/contrasts.csv \
        --de-dir results/deseq2/differential_expression \
        --out results/deseq2/DESeq2_master.csv
"""
import argparse
import csv
import os
import sys

NA_VALUES = {"", "NA", "NaN", "nan", "NULL"}

OUT_COLUMNS = [
    "Contrast_ID", "Comparison", "Test_Group", "Reference_Group",
    "Gene_ID", "BaseMean", "log2FoldChange", "SE", "Stat", "PValue", "Padj",
    "Regulation",
]


def to_float(value):
    """Return a float, or None for NA/empty/unparsable values."""
    value = value.strip()
    if value in NA_VALUES:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def classify(log2fc, padj, padj_cut, lfc_cut):
    fc, fdr = to_float(log2fc), to_float(padj)
    if fc is None or fdr is None or fdr >= padj_cut:
        return "Not significant"
    if fc >= lfc_cut:
        return "Upregulated"
    if fc <= -lfc_cut:
        return "Downregulated"
    return "Not significant"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--contrasts", required=True, help="Contrast table CSV")
    parser.add_argument("--de-dir", required=True, help="Directory holding the per-contrast result folders")
    parser.add_argument("--out", required=True, help="Output master CSV")
    parser.add_argument("--padj", type=float, default=0.05, help="Adjusted p-value cutoff (default 0.05)")
    parser.add_argument("--lfc", type=float, default=1.0, help="Absolute log2FC cutoff (default 1)")
    args = parser.parse_args()

    with open(args.contrasts, newline="") as fh:
        contrasts = [{k: v.strip() for k, v in row.items()} for row in csv.DictReader(fh)]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)

    total_rows = 0
    with open(args.out, "w", newline="") as outfile:
        writer = csv.writer(outfile, lineterminator="\n")
        writer.writerow(OUT_COLUMNS)

        for c in contrasts:
            folder = f"{c['Contrast_ID']}_{c['Comparison']}"
            path = os.path.join(args.de_dir, folder, "all_results.csv")
            if not os.path.exists(path):
                sys.exit(f"ERROR: missing results file: {path}")

            with open(path, newline="") as infile:
                for row in csv.DictReader(infile):
                    writer.writerow([
                        c["Contrast_ID"], c["Comparison"], c["Test_Group"], c["Reference_Group"],
                        row["Geneid"], row["baseMean"], row["log2FoldChange"], row["lfcSE"],
                        row["stat"], row["pvalue"], row["padj"],
                        classify(row["log2FoldChange"], row["padj"], args.padj, args.lfc),
                    ])
                    total_rows += 1

    print(f"DESeq2 master table created: {args.out}")
    print(f"Contrasts merged: {len(contrasts)}")
    print(f"Total rows: {total_rows}")


if __name__ == "__main__":
    main()
