#!/usr/bin/env python3
import pandas as pd
import argparse
import sys

def filter_counts(input_file, output_file, plasmid_col_name='Plasmid_Pool', min_count=50, min_guides=3):
    """
    Applies three sequential filters to a MAGeCK count file:
    1. Removes sgRNAs tagged as '_noncoding_'.
    2. Removes sgRNAs with counts below min_count in the Plasmid_Pool.
    3. Removes simple (non-overlapping) ORFs with fewer than min_guides, UNLESS 
       the simple ORF is a component of a retained overlapping target.
    """
    
    try:
        # Load the count file (assuming tab-separated)
        df = pd.read_csv(input_file, sep='\t')
    except FileNotFoundError:
        print(f"Error: Input file '{input_file}' not found.", file=sys.stderr)
        return
    except Exception as e:
        print(f"Error reading file: {e}", file=sys.stderr)
        return

    initial_rows = len(df)
    print(f"\n--- Starting Count File Filtering ---")
    print(f"Initial row count: {initial_rows}")
    
    df_current = df.copy()

    # --- FILTER 1: Remove non-coding sgRNAs ---
    noncoding_mask = df_current['Gene'].str.contains('_noncoding', case=False, na=False)
    df_filtered_1 = df_current[~noncoding_mask].copy()
    
    removed_1 = len(df_current) - len(df_filtered_1)
    print(f"\n[Filter 1: Non-coding] Removed {removed_1} sgRNAs.")
    
    df_current = df_filtered_1

    # --- FILTER 2: Remove low-count sgRNAs in Plasmid_Pool ---
    if plasmid_col_name not in df_current.columns:
        print(f"Error: Required column '{plasmid_col_name}' not found in the file.", file=sys.stderr)
        return

    low_count_mask = df_current[plasmid_col_name] < min_count
    df_filtered_2 = df_current[~low_count_mask].copy()
    
    removed_2 = len(df_current) - len(df_filtered_2)
    print(f"[Filter 2: Low Counts] Removed {removed_2} sgRNAs (Count < {min_count} in '{plasmid_col_name}').")
    
    df_current = df_filtered_2
    rows_before_filter_3 = len(df_current)

    # --- FILTER 3: Remove simple ORFs with < min_guides (Updated Logic) ---
    
    # 3a. Calculate the current number of sgRNAs per gene/ORF
    gene_counts = df_current.groupby('Gene')['sgRNA'].count().reset_index(name='sgRNA_count')
    
    # 3b. Identify ALL ORFs involved in composite targets
    composite_genes = gene_counts[gene_counts['Gene'].str.contains(':', na=False)]['Gene'].tolist()
    
    all_composite_components = set()
    for composite in composite_genes:
        # Split by colon and add all individual ORF names to the set
        for component in composite.split(':'):
            all_composite_components.add(component)

    # 3c. Identify simple ORFs to remove:
    # A simple ORF is removed IF it has < min_guides AND it is NOT a component of a composite target.
    
    simple_low_count_orfs = gene_counts[
        (~gene_counts['Gene'].str.contains(':', na=False)) & # Is a simple ORF (no colon)
        (gene_counts['sgRNA_count'] < min_guides)           # Has too few guides
    ]['Gene'].tolist()

    # Filter out any ORF that is a component of a composite target from the removal list
    ORFS_TO_REMOVE = [
        orf for orf in simple_low_count_orfs 
        if orf not in all_composite_components
    ]

    # 3d. Perform the removal
    df_final = df_current[~df_current['Gene'].isin(ORFS_TO_REMOVE)].copy()
    
    # Calculate the number of sgRNAs removed by this filter
    sgRNAs_removed_3 = rows_before_filter_3 - len(df_final)
    ORFs_removed_3 = len(ORFS_TO_REMOVE)
    print(f"[Filter 3: Guide Count (Updated)] Removed {sgRNAs_removed_3} sgRNAs from {ORFs_removed_3} simple ORFs (Min {min_guides} guides required, unless component of overlapping target).")

    # --- Summary and Save ---
    total_removed = initial_rows - len(df_final)
    print(f"\nTotal sgRNAs remaining: {len(df_final)}")
    print(f"Total sgRNAs removed: {total_removed}")

    # Ensure the output maintains the original column order
    df_final = df_final[df.columns]
    df_final.to_csv(output_file, sep='\t', index=False)
    print(f"Filtered data saved to {output_file}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Filter MAGeCK count files based on three quality control rules."
    )
    parser.add_argument('input_file', help='Path to the input MAGeCK .count.txt file.')
    parser.add_argument('output_file', help='Path for the output filtered .count.txt file.')
    parser.add_argument('--plasmid_col', default='Plasmid_Pool', help="Name of the plasmid pool column (default: 'Plasmid_Pool').")
    parser.add_argument('--min_count', type=int, default=50, help='Minimum read count required in the plasmid pool (default: 50).')
    parser.add_argument('--min_guides', type=int, default=3, help='Minimum number of guides required for non-overlapping ORFs (default: 3).')

    args = parser.parse_args()
    filter_counts(args.input_file, args.output_file, args.plasmid_col, args.min_count, args.min_guides)