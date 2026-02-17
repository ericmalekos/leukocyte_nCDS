#!/usr/bin/env python3
# Intersect genes across 2 or 3 DE result tables and emit each file's log2FC/padj
# for genes in the intersection. Also prints per-file intersection fractions.

import argparse
import sys
from pathlib import Path
import pandas as pd


def load_df(path: str, gene_col: str, lfc_col: str, padj_col: str) -> pd.DataFrame:
    try:
        df = pd.read_csv(path, sep=None, engine="python")
    except Exception as e:
        print(f"ERROR reading {path}: {e}", file=sys.stderr)
        sys.exit(1)

    missing = [c for c in (gene_col, lfc_col, padj_col) if c not in df.columns]
    if missing:
        print(
            f"{path}: missing required column(s): {missing}\n"
            f"Available columns: {list(df.columns)}",
            file=sys.stderr,
        )
        sys.exit(2)

    df = df[[gene_col, lfc_col, padj_col]].dropna(subset=[gene_col])
    df = df.drop_duplicates(subset=[gene_col], keep="first")
    return df


def main():
    ap = argparse.ArgumentParser(
        description="Intersect genes across TWO or THREE files and print each file's log2FC/padj for shared genes."
    )
    ap.add_argument("files", nargs="+", help="Input DE tables (TSV/CSV, .gz OK)")
    ap.add_argument("--gene-col", default="gene", help="Gene column name (default: gene)")
    ap.add_argument("--lfc-col", default="log2FoldChange", help="log2FC column (default: log2FoldChange)")
    ap.add_argument("--padj-col", default="padj", help="Adjusted p-value column (default: padj)")
    ap.add_argument("--out", default="-", help="Output TSV path (default: '-' = stdout)")
    args = ap.parse_args()

    if not (2 <= len(args.files) <= 3):
        ap.error("Provide 2 or 3 input files.")

    # Load all inputs
    dfs = []
    names = []
    for p in args.files:
        if not Path(p).exists():
            print(f"File not found: {p}", file=sys.stderr)
            sys.exit(3)
        df = load_df(p, args.gene_col, args.lfc_col, args.padj_col)
        dfs.append(df)
        names.append(Path(p).stem)

    # Compute intersection of genes across all inputs
    gene_sets = [set(df[args.gene_col].astype(str)) for df in dfs]
    inter_genes = set.intersection(*gene_sets)
    K = len(inter_genes)

    # Print per-file fractions to stderr
    for nm, s in zip(names, gene_sets):
        N = len(s)
        frac = (K / N) if N else 0.0
        print(f"{nm}: intersection = {K} / {N}  (fraction={frac:.4f}, {frac*100:.1f}%)", file=sys.stderr)

    if K == 0:
        # nothing to output; still exit success
        if args.out == "-" or not args.out:
            # print header so downstream tools don't choke (optional; comment out if undesired)
            header_cols = ["gene"] + [f"log2FC_{nm}" for nm in names] + [f"padj_{nm}" for nm in names]
            print("\t".join(header_cols))
        sys.exit(0)

    # Build merged output with columns for each file
    out = (
        dfs[0][dfs[0][args.gene_col].astype(str).isin(inter_genes)]
        .rename(columns={args.gene_col: "gene", args.lfc_col: f"log2FC_{names[0]}", args.padj_col: f"padj_{names[0]}"})
        .loc[:, ["gene", f"log2FC_{names[0]}", f"padj_{names[0]}"]]
    )

    for i in range(1, len(dfs)):
        part = (
            dfs[i][dfs[i][args.gene_col].astype(str).isin(inter_genes)]
            .rename(columns={args.gene_col: "gene", args.lfc_col: f"log2FC_{names[i]}", args.padj_col: f"padj_{names[i]}"})
            .loc[:, ["gene", f"log2FC_{names[i]}", f"padj_{names[i]}"]]
        )
        out = out.merge(part, on="gene", how="inner")

    out = out.sort_values("gene")

    # Write TSV
    if args.out == "-" or not args.out:
        out.to_csv(sys.stdout, sep="\t", index=False)
    else:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(args.out, sep="\t", index=False)

    # Summary line to stderr
    print(f"Shared genes across {len(dfs)} file(s): {K}", file=sys.stderr)


if __name__ == "__main__":
    main()
