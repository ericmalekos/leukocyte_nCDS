#!/usr/bin/env python3
import os, argparse, glob
import pandas as pd

parser = argparse.ArgumentParser(description="Merge Salmon quant.sf TPMs and add gene names")
parser.add_argument("root_dir", type=str, help="Root dir containing subdirs with quant.sf")
parser.add_argument("gene_info", type=str, help="TSV: transcript_id <tab> gene_name (no header OK)")
parser.add_argument("-o", "--out", type=str, default="-", help="Output TSV (default: stdout)")
args = parser.parse_args()

# Read transcript->gene map (headerless or with header both OK)
gi = pd.read_csv(args.gene_info, sep="\t", header=None, usecols=[0,1],
                 names=["transcript_id","gene_name"])
gi["transcript_id"] = gi["transcript_id"].astype(str).str.split(".").str[0]

# optional: detect duplicate transcript->gene mappings
dups = gi.duplicated(subset="transcript_id", keep=False)
if dups.any():
    # keep first mapping; you can change behavior if needed
    # (e.g., prefer the most common gene_name)
    gi = gi.drop_duplicates(subset="transcript_id", keep="first")

gi = gi.set_index("transcript_id")

# Find all quant.sf files
quant_paths = sorted(glob.glob(os.path.join(args.root_dir, "**", "quant.sf"), recursive=True))

series_list = []
col_names   = []

for qp in quant_paths:
    sample = os.path.basename(os.path.dirname(qp))  # parent dir name
    # Load minimal columns, reduce dtype
    df = pd.read_csv(qp, sep="\t", usecols=["Name","TPM"],
                     dtype={"Name":"string","TPM":"float32"})

    # strip version, aggregate duplicates
    df["transcript_id"] = df["Name"].str.split(".").str[0]
    s = (df.groupby("transcript_id", as_index=True, sort=False)["TPM"]
           .sum())  # or .mean()

    # align to gene index (gi.index is unique now)
    s = s.reindex(gi.index)
    s.name = f"{sample}_TPM"
    series_list.append(s)
    col_names.append(s.name)

# Concatenate once (transcripts x samples), then add gene_name
wide = pd.concat(series_list, axis=1)
wide.insert(0, "gene_name", gi["gene_name"])  # keep gene_name as first column

# Order columns: transcript_id, gene_name, then samples
wide.index.name = "transcript_id"
wide = wide.reset_index()

# Write output
if args.out == "-" or args.out == "/dev/stdout":
    print(wide.to_csv(sep="\t", index=False))
else:
    wide.to_csv(args.out, sep="\t", index=False)

