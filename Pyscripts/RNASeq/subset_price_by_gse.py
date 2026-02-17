#!/usr/bin/env python3
import argparse
import sys
import csv
from pathlib import Path
import pandas as pd

RETAIN_COLS = ["Gene", "Id", "Type", "FDR", "GSE", "File", "GenomePos", "Symbol", "Gene_Type"]

def clean_gene_type(gt: str) -> str:
    if pd.isna(gt):
        return gt
    s = str(gt).strip()
    s_lower = s.lower()
    if s_lower in {"protein_coding", "protein-coding", "protein coding"}:
        return "protein_coding"
    if s_lower in {"lncrna", "lnc_rna", "lnc-rna"}:
        return "lncRNA"
    return s

def split_list_field(val: str, sep: str = ","):
    if pd.isna(val):
        return []
    return [x.strip() for x in str(val).split(sep)]

def selective_extract_by_file_and_gse(df: pd.DataFrame, target_gse: str, sep: str = ",") -> pd.DataFrame:
    """
    For each row:
      - split GSE, File, FDR into lists
      - produce a new row for any index i where:
            (File[i] contains target_gse) AND (GSE[i] == target_gse) AND (FDR[i] exists)
      - if list lengths mismatch, fall back to indices where GSE[i] == target_gse
        and then verify aligned File[i] contains the target and FDR[i] exists.
    """
    recs = []
    skipped_no_match = 0
    skipped_missing_fdr = 0

    for _, row in df.iterrows():
        gse_list  = split_list_field(row["GSE"],  sep)
        file_list = split_list_field(row["File"], sep)
        fdr_list  = split_list_field(row["FDR"],  sep)

        n_gse, n_file, n_fdr = len(gse_list), len(file_list), len(fdr_list)

        # Candidate indices: where GSE equals target
        idxs = [i for i, g in enumerate(gse_list) if g == target_gse]
        if not idxs:
            skipped_no_match += 1
            continue

        for i in idxs:
            # Check aligned File and FDR if available
            file_ok = (i < n_file) and (target_gse in file_list[i])
            fdr_ok  = (i < n_fdr)  and (fdr_list[i] != "")

            if file_ok and fdr_ok:
                new_row = row.to_dict()
                new_row["GSE"]  = gse_list[i]          # exact == target_gse by construction
                new_row["File"] = file_list[i]         # contains target_gse
                new_row["FDR"]  = fdr_list[i]          # paired FDR
                recs.append(new_row)
            else:
                # If file does not contain target or FDR missing, skip
                skipped_missing_fdr += (0 if fdr_ok else 1)
                # silently skip file mismatches (we only want exact GSE + file containing target)

    if not recs:
        return pd.DataFrame(columns=df.columns)

    return pd.DataFrame.from_records(recs, columns=df.columns)

def main():
    ap = argparse.ArgumentParser(
        description="Subset PRICE TSV by a target GSE using File/FDR pairing and exact GSE match."
    )
    ap.add_argument("--input", required=True, help="Input TSV (e.g., price_final.tsv)")
    ap.add_argument("--gse", required=True, help='Target GSE (exact), e.g. "GSE62134"')
    ap.add_argument("--out-prefix", required=True, help="Output prefix for files")
    ap.add_argument("--top-protein", type=int, default=20, help="Top N protein_coding by FDR (default: 20)")
    ap.add_argument("--top-lnc", type=int, default=10, help="Top N lncRNA by FDR (default: 10)")
    ap.add_argument("--names-column", choices=["Symbol","Gene"], default="Symbol",
                    help="Which column to use for the gene-name lists (default: Symbol)")
    args = ap.parse_args()

    inp = Path(args.input)
    if not inp.exists():
        sys.exit(f"[ERROR] Input file not found: {inp}")

    # Read as strings
    df = pd.read_csv(inp, sep="\t", dtype=str, quoting=csv.QUOTE_NONE, keep_default_na=False, na_values=[""])
    missing = [c for c in RETAIN_COLS if c not in df.columns]
    if missing:
        sys.exit(f"[ERROR] Missing required columns in input: {missing}")

    # Keep only the needed columns and normalize Gene_Type
    df = df[RETAIN_COLS].copy()
    df["Gene_Type"] = df["Gene_Type"].apply(clean_gene_type)

    # Extract rows aligned by File/FDR with exact GSE match
    df_sel = selective_extract_by_file_and_gse(df, target_gse=args.gse, sep=",")
    if df_sel.empty:
        sys.exit(f"[ERROR] No rows matched: File entry containing '{args.gse}' with GSE == '{args.gse}' and a paired FDR.")

    # Parse FDR to numeric and sort
    df_sel["FDR_num"] = pd.to_numeric(df_sel["FDR"], errors="coerce")
    df_sel = df_sel.dropna(subset=["FDR_num"]).sort_values("FDR_num", ascending=True).reset_index(drop=True)
    if df_sel.empty:
        sys.exit("[ERROR] All FDR values were non-numeric after parsing.")

    # Top lists per Gene_Type
    top_pro = df_sel[df_sel["Gene_Type"] == "protein_coding"].head(args.top_protein)
    top_lnc = df_sel[df_sel["Gene_Type"] == "lncRNA"].head(args.top_lnc)

    # Pick name column with fallback
    name_col = args.names_column
    def pick_name(row):
        sym = (row.get("Symbol") or "").strip()
        gen = (row.get("Gene") or "").strip()
        return (sym if name_col == "Symbol" else gen) or (gen if name_col == "Symbol" else sym)

    def dedup_keep_order(seq):
        seen, out = set(), []
        for x in seq:
            if x and x not in seen:
                seen.add(x); out.append(x)
        return out

    pro_names = dedup_keep_order([pick_name(r) for _, r in top_pro.iterrows()])
    lnc_names = dedup_keep_order([pick_name(r) for _, r in top_lnc.iterrows()])

    out_prefix = Path(args.out_prefix)

    # 1) Full filtered, sorted TSV
    sorted_tsv = out_prefix.with_suffix(".filtered_sorted.tsv")
    cols_order = [c for c in df_sel.columns if c != "FDR_num"] + ["FDR_num"]
    df_sel[cols_order].to_csv(sorted_tsv, sep="\t", index=False)
    print(f"[OK] Wrote: {sorted_tsv}")

    # 2) Gene lists
    pro_txt = out_prefix.with_suffix(".protein_coding_genes.txt")
    lnc_txt = out_prefix.with_suffix(".lncRNA_genes.txt")
    pro_txt.write_text("\n".join(pro_names) + ("\n" if pro_names else ""))
    lnc_txt.write_text("\n".join(lnc_names) + ("\n" if lnc_names else ""))
    print(f"[OK] Wrote: {pro_txt} (n={len(pro_names)})")
    print(f"[OK] Wrote: {lnc_txt} (n={len(lnc_names)})")

if __name__ == "__main__":
    pd.options.mode.copy_on_write = True
    main()
