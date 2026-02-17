#!/usr/bin/env python3
"""
Script to plot ncORF vs noncoding comparisons from pre-calculated permutation results.

Usage:
    python plot_ncorfs.py --input results.tsv --genes Zeb2os,Gm5523,Sgk3 --output ./output_plots/
"""

import argparse
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os


def filter_for_global_plot(results_df):
    """
    Filter results for global plot:
    1. ORF must have at least 4 entries in orf_values
    2. Remove exact duplicates in orf_values (keep one per unique set)
    
    Returns:
    --------
    filtered_df : pd.DataFrame
        Filtered results
    """
    # Filter 1: Keep only ncORFs with >= 4 guides
    results_df = results_df.copy()
    results_df['n_orf_values'] = results_df['orf_values'].apply(lambda x: len(x.split(',')))
    results_df = results_df[results_df['n_orf_values'] >= 4]
    
    if results_df.empty:
        return pd.DataFrame()
    
    # Filter 2: Remove exact duplicates in orf_values (keep best p-value for each unique set)
    # Group by orf_values and keep the row with minimum p-value
    results_df = results_df.sort_values('p_value').groupby('orf_values', as_index=False).first()
    
    return results_df


def filter_results_by_criteria(results_df):
    """
    Filter results for individual gene plots:
    1. ORF must have at least 4 entries in orf_values
    2. Remove duplicate orf_values within each gene (keep first occurrence)
    
    Returns:
    --------
    filtered_df : pd.DataFrame
        Filtered results
    """
    filtered_rows = []
    
    for gene in results_df['gene'].unique():
        gene_results = results_df[results_df['gene'] == gene].copy()
        
        # Filter 1: Keep only ncORFs with >= 4 guides
        gene_results['n_orf_values'] = gene_results['orf_values'].apply(lambda x: len(x.split(',')))
        gene_results = gene_results[gene_results['n_orf_values'] >= 4]
        
        if gene_results.empty:
            continue
        
        # Filter 2: Remove duplicate orf_values within this gene
        # Keep only the first occurrence of each unique orf_values string
        gene_results = gene_results.drop_duplicates(subset='orf_values', keep='first')
        
        filtered_rows.extend([row for _, row in gene_results.iterrows()])
    
    if filtered_rows:
        return pd.DataFrame(filtered_rows).reset_index(drop=True)
    else:
        return pd.DataFrame()


def reformat_for_half_violin_plot_unique_noncoding(results_df):
    """
    Reformats the results_df so that:
    - Each ncORF gets its own row per value
    - One shared 'noncoding' row per value
    """
    new_rows = []

    # Add all ORF entries
    for _, row in results_df.iterrows():
        orf_id = row['ncORF_id']
        pval = row['p_value']
        orf_vals = [float(x) for x in row['orf_values'].split(',')]

        for val in orf_vals:
            new_rows.append({'ID': orf_id, 'value': val, 'p_value': pval})

    # Use noncoding values from the first row
    if not results_df.empty:
        noncoding_vals = [float(x) for x in results_df.iloc[0]['noncoding_values'].split(',')]
        for val in noncoding_vals:
            new_rows.append({'ID': 'noncoding', 'value': val, 'p_value': np.nan})

    return pd.DataFrame(new_rows)


def extract_gene_name(id_val):
    """
    Extract gene name from ID, handling XLOC genes specially.
    
    Examples:
    - "XLOC_012345_ncORF_1" -> "XLOC_012345"
    - "Zeb2os_ncORF_1" -> "Zeb2os"
    - "Gm5523_noncoding" -> "Gm5523"
    """
    parts = id_val.split('_')
    if parts[0] == 'XLOC' and len(parts) >= 2:
        return f"{parts[0]}_{parts[1]}"
    else:
        return parts[0]


def plot_global_significance(results_df, output_dir, fdr_line=0.05):
    """
    Create a global plot of -log10(p-value) for all ncORFs, ranked by significance.
    Uses less stringent filtering than individual gene plots.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        Full results dataframe (will be filtered within function)
    output_dir : str
        Output directory for plot
    fdr_line : float
        FDR threshold to draw as horizontal line (if FDR column exists)
    """
    # Apply global plot filtering
    print("\nFiltering for global plot:")
    print(f"  Original: {len(results_df)} ncORFs")
    
    plot_df = filter_for_global_plot(results_df)
    
    print(f"  After filtering (>=4 guides, remove exact duplicate orf_values): {len(plot_df)} ncORFs")
    
    if plot_df.empty:
        print("No data to plot global significance after filtering")
        return
    
    # Sort by p-value
    plot_df = plot_df.sort_values('p_value').reset_index(drop=True)
    plot_df['rank'] = range(1, len(plot_df) + 1)
    plot_df['neg_log10_pval'] = -np.log10(plot_df['p_value'])
    
    # Replace inf values (from p=0) with a high value
    max_finite = plot_df.loc[np.isfinite(plot_df['neg_log10_pval']), 'neg_log10_pval'].max()
    if np.isfinite(max_finite):
        plot_df.loc[np.isinf(plot_df['neg_log10_pval']), 'neg_log10_pval'] = max_finite + 1
    
    plt.rcParams.update({'font.size': 8})
    fig, ax = plt.subplots(figsize=(10, 6))
    
    # Color by significance
    colors = []
    for _, row in plot_df.iterrows():
        if row['p_value'] < 0.00001:
            colors.append('#d62728')  # red
        elif row['p_value'] < 0.0001:
            colors.append('#ff7f0e')  # orange
        elif row['p_value'] < 0.001:
            colors.append('#2ca02c')  # green
        elif row['p_value'] < 0.01:
            colors.append('#1f77b4')  # blue
        else:
            colors.append('#7f7f7f')  # gray
    
    # Scatter plot
    ax.scatter(plot_df['rank'], plot_df['neg_log10_pval'], 
               c=colors, alpha=0.6, s=30, edgecolors='black', linewidth=0.5)
    
    # Add horizontal lines for significance thresholds
    ax.axhline(-np.log10(0.01), color='blue', linestyle='--', linewidth=1, alpha=0.5, label='p = 0.01')
    ax.axhline(-np.log10(0.001), color='green', linestyle='--', linewidth=1, alpha=0.5, label='p = 0.001')
    ax.axhline(-np.log10(0.0001), color='orange', linestyle='--', linewidth=1, alpha=0.5, label='p = 0.0001')
    ax.axhline(-np.log10(0.00001), color='red', linestyle='--', linewidth=1, alpha=0.5, label='p = 0.00001')
    
    # Add FDR line if available
    if 'FDR' in plot_df.columns and fdr_line is not None:
        # Find the p-value corresponding to FDR threshold
        fdr_subset = plot_df[plot_df['FDR'] <= fdr_line]
        if not fdr_subset.empty:
            fdr_pval_threshold = fdr_subset['p_value'].max()
            ax.axhline(-np.log10(fdr_pval_threshold), color='purple', linestyle=':', 
                      linewidth=1.5, alpha=0.7, label=f'FDR = {fdr_line}')
    
    ax.set_xlabel('Rank (sorted by p-value)', fontsize=10)
    ax.set_ylabel('-log$_{10}$(p-value)', fontsize=10)
    ax.set_title(f'Global ncORF Significance (n={len(plot_df)} ncORFs)', fontsize=12)
    ax.legend(loc='upper right', fontsize=8)
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    # Save plots
    os.makedirs(output_dir, exist_ok=True)
    svg_path = os.path.join(output_dir, "global_significance.svg")
    png_path = os.path.join(output_dir, "global_significance.png")
    pdf_path = os.path.join(output_dir, "global_significance.pdf")
    
    plt.savefig(svg_path, format='svg', bbox_inches='tight')
    plt.savefig(png_path, format='png', dpi=1200, bbox_inches='tight')
    plt.savefig(pdf_path, format='pdf', bbox_inches='tight')
    
    plt.close()
    
    print(f"\nGlobal significance plot saved:")
    print(f"  {svg_path}")
    print(f"  {png_path}")
    print(f"  {pdf_path}")


def plot_single_violin_per_group(df, title='', ylabel="log$_{2}$(fold-change)",
                                 output_dir="/home/eric/Projects/sORFs/FinalAnalysis/Screen/Candidate_Figures/",
                                 width=None, height=4):
    """
    Plots a single half-violin per group including one shared 'noncoding' group,
    with significance bars and consistent coloring.
    
    Parameters:
    -----------
    width : float or None
        Fixed width in inches. If None, scales with number of groups (0.6 * n_groups)
    height : float
        Fixed height in inches (default: 4)
    """
    plt.rcParams.update({'font.size': 7})

    sns.set(style='whitegrid')
    base_palette = sns.color_palette('bone', n_colors=df['ID'].nunique())
    
    # Sort IDs alphabetically with 'noncoding' first
    all_ids = sorted(df['ID'].unique())
    
    # Extract gene name using XLOC-aware function
    gene_name = None
    for id_val in all_ids:
        if 'noncoding' not in id_val:
            gene_name = extract_gene_name(id_val)
            break
    
    if gene_name is None:
        # Fallback if no ncORF found
        gene_name = extract_gene_name(all_ids[0])
    
    noncoding_label = next((x for x in all_ids if 'noncoding' in x), None)
    if noncoding_label:
        all_ids = [noncoding_label] + [x for x in all_ids if x != noncoding_label]

    new_labels = []
    for id_val in all_ids:
        if 'noncoding' in id_val:
            new_labels.append("noncoding")
        else:
            parts = id_val.split('_')
            # Handle XLOC genes
            if parts[0] == 'XLOC' and len(parts) >= 4:
                # XLOC_012345_ncORF_1 -> "ncORF 1"
                new_labels.append(f"{parts[2]} {parts[3]}")
            elif len(parts) >= 3:
                # Regular gene: Gene_ncORF_1 -> "ncORF 1"
                new_labels.append(f"{parts[1]} {parts[2]}")
            elif len(parts) == 2:
                new_labels.append(f"{parts[1]}")
            else:
                new_labels.append(id_val)  # fallback
    
    # Set category order
    df['ID'] = pd.Categorical(df['ID'], categories=all_ids, ordered=True)
    
    # Assign a color to each ID
    palette_dict = {id_val: base_palette[i] for i, id_val in enumerate(all_ids)}
    
    # Calculate figure width
    if width is None:
        width = len(all_ids) * 0.6
    
    fig, ax = plt.subplots(figsize=(width, height))
    
    # Plot half violin
    sns.violinplot(x="ID", y="value", data=df, dodge=False, hue="ID",
                   density_norm='width', inner=None, palette=palette_dict, ax=ax, linewidth=0.25)

    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    for violin in ax.collections:
        bbox = violin.get_paths()[0].get_extents()
        x0, y0, width_bbox, height_bbox = bbox.bounds
        violin.set_clip_path(plt.Rectangle((x0, y0), width_bbox / 2, height_bbox, transform=ax.transData))
    
    # Add boxplot
    sns.boxplot(x="ID", y="value", data=df, saturation=1, showfliers=False,
                width=0.3, boxprops={'zorder': 3, 'facecolor': 'none'}, ax=ax)
    
    # Add stripplot
    old_len_collections = len(ax.collections)
    sns.stripplot(x="ID", y="value", data=df, dodge=False, ax=ax, size=3,
                  palette=palette_dict, hue="ID", linewidth=0.25, edgecolor='black')
    
    for dots in ax.collections[old_len_collections:]:
        dots.set_offsets(dots.get_offsets() + np.array([0.12, 0]))
    
    ax.set_xlim(xlim)
    ax.set_ylim(ylim[0], ylim[1] + 0.1 * (ylim[1] - ylim[0]))  # Extra space
    ax.set_xlabel("")
    ax.set_ylabel(ylabel, fontsize=7)
    ax.tick_params(axis='y', labelsize=6)
    ax.set_xticklabels(new_labels, fontsize=6.5)

    # Significance bars with adjusted thresholds
    sig_results = df.dropna(subset=['p_value']).drop_duplicates('ID')
    sig_results = sig_results[sig_results['p_value'] < 0.01]
    height_base = ylim[1] - 0.25
    height_step = 0.05 * (ylim[1] - ylim[0])
    
    sig_results['span'] = sig_results['ID'].apply(lambda x: abs(all_ids.index(x) - all_ids.index(noncoding_label)))
    sig_results = sig_results.sort_values('span')
    
    for i, (_, row) in enumerate(sig_results.iterrows()):
        x1 = all_ids.index(noncoding_label)
        x2 = all_ids.index(row['ID'])
        y = height_base + i * height_step
        ax.plot([x1, x1, x2, x2], [y - 0.02, y, y, y - 0.02], lw=0.75, color='black')
        
        # Adjusted p-value thresholds
        p = row['p_value']
        if p < 0.00001:
            stars = "****"
        elif p < 0.0001:
            stars = "***"
        elif p < 0.001:
            stars = "**"
        elif p < 0.01:
            stars = "*"
        else:
            stars = ""
        
        ax.text((x1 + x2) / 2, y + 0.00, stars, ha='center', va='bottom', color='black', fontsize=7)
    
    plt.title(title, fontsize=7)
    plt.tight_layout()
    
    if output_dir is None:
        output_dir = "."
    
    os.makedirs(output_dir, exist_ok=True)

    filename = f"{gene_name}"
    # Full paths
    svg_path = os.path.join(output_dir, f"{filename}.svg")
    png_path = os.path.join(output_dir, f"{filename}.png")
    pdf_path = os.path.join(output_dir, f"{filename}.pdf")
    
    # Save the plots
    plt.savefig(svg_path, format='svg', bbox_inches='tight')
    plt.savefig(png_path, format='png', dpi=1200, bbox_inches='tight')
    plt.savefig(pdf_path, format='pdf', bbox_inches='tight')
    
    plt.close()
    
    print(f"  Saved: {svg_path}")
    print(f"  Saved: {png_path}")
    print(f"  Saved: {pdf_path}")


def main():
    parser = argparse.ArgumentParser(
        description='Plot ncORF vs noncoding comparisons from pre-calculated permutation results.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s --input results.tsv --genes Zeb2os,Gm5523,Sgk3 --output ./plots/
  %(prog)s -i results.tsv -g Zeb2os -o ./plots/
  %(prog)s -i results.tsv --all --output ./plots/
  %(prog)s -i results.tsv -g Zeb2os --fdr-cutoff 0.05 -o ./plots/
  %(prog)s -i results.tsv -g Zeb2os -o ./plots/ --width 8 --height 6
  %(prog)s -i results.tsv -g XLOC_012345 -o ./plots/
  %(prog)s -i results.tsv --all -o ./plots/ --global-only

Filters:
  Global plot: ncORFs with >=4 gRNAs, remove exact duplicate orf_values
  Gene plots: ncORFs with >=4 gRNAs, per-gene deduplication if all identical

P-value significance levels:
  * p < 0.01
  ** p < 0.001
  *** p < 0.0001
  **** p < 0.00001
        """
    )
    
    parser.add_argument('-i', '--input', required=True,
                        help='Input TSV file with pre-calculated results (dropout_ncORF_comparisons.tsv format)')
    parser.add_argument('-g', '--genes', 
                        help='Comma-separated list of gene names (e.g., Zeb2os,Gm5523,XLOC_012345). If not provided, uses --all')
    parser.add_argument('--all', action='store_true',
                        help='Plot all genes in the results file')
    parser.add_argument('-o', '--output', required=True,
                        help='Output directory for plots')
    parser.add_argument('--ylabel', default='log$_{2}$(fold-change)',
                        help='Y-axis label for plots (default: log₂(fold-change))')
    parser.add_argument('--fdr-cutoff', type=float,
                        help='Only plot genes with at least one ncORF below this FDR cutoff (plots all ncORFs for qualifying genes)')
    parser.add_argument('--pval-cutoff', type=float,
                        help='Only plot genes with at least one ncORF below this p-value cutoff (plots all ncORFs for qualifying genes)')
    parser.add_argument('--width', type=float,
                        help='Fixed figure width in inches (default: auto-scale with 0.6 inches per group)')
    parser.add_argument('--height', type=float, default=4,
                        help='Fixed figure height in inches (default: 4)')
    parser.add_argument('--global-only', action='store_true',
                        help='Only generate global significance plot, skip individual gene plots')
    parser.add_argument('--fdr-line', type=float, default=0.05,
                        help='FDR threshold for horizontal line in global plot (default: 0.05)')
    
    args = parser.parse_args()
    
    # Validate gene selection
    if not args.genes and not args.all and not args.global_only:
        parser.error("Must specify either --genes, --all, or --global-only")
    
    if args.genes and args.all:
        parser.error("Cannot specify both --genes and --all")
    
    print(f"Loading results from: {args.input}")
    try:
        results_df_original = pd.read_csv(args.input, sep='\t')
    except Exception as e:
        print(f"Error loading file: {e}", file=sys.stderr)
        sys.exit(1)
    
    # Verify required columns
    required_cols = ['gene', 'ncORF_id', 'p_value', 'orf_values', 'noncoding_values']
    missing_cols = [col for col in required_cols if col not in results_df_original.columns]
    if missing_cols:
        print(f"Error: Missing required columns: {', '.join(missing_cols)}", file=sys.stderr)
        print(f"Available columns: {', '.join(results_df_original.columns)}", file=sys.stderr)
        sys.exit(1)
    
    # Create output directory
    os.makedirs(args.output, exist_ok=True)
    print(f"Output directory: {args.output}")
    
    # Generate global significance plot (uses its own filtering)
    plot_global_significance(results_df_original, args.output, fdr_line=args.fdr_line)
    
    if args.global_only:
        print("\n--global-only specified, skipping individual gene plots")
        return
    
    # Now apply filtering for individual gene plots
    print("\nFiltering for individual gene plots:")
    print(f"  Original: {len(results_df_original)} ncORFs")
    
    results_df = filter_results_by_criteria(results_df_original)
    print(f"  After filtering (>=4 guides, deduplicate identical values per gene): {len(results_df)} ncORFs")
    
    if results_df.empty:
        print("No results after filtering for gene plots!", file=sys.stderr)
        sys.exit(1)
    
    # Apply cutoffs if specified
    if args.fdr_cutoff is not None:
        if 'FDR' not in results_df.columns:
            print("Error: --fdr-cutoff specified but 'FDR' column not found in input", file=sys.stderr)
            sys.exit(1)
        print(f"  Filtering for genes with at least one ncORF with FDR < {args.fdr_cutoff}")
        sig_genes = results_df[results_df['FDR'] < args.fdr_cutoff]['gene'].unique()
        orig_genes = results_df['gene'].nunique()
        results_df = results_df[results_df['gene'].isin(sig_genes)]
        print(f"  Kept {len(sig_genes)}/{orig_genes} genes (all ncORFs included for qualifying genes)")
    
    if args.pval_cutoff is not None:
        print(f"  Filtering for genes with at least one ncORF with p-value < {args.pval_cutoff}")
        sig_genes = results_df[results_df['p_value'] < args.pval_cutoff]['gene'].unique()
        orig_genes = results_df['gene'].nunique()
        results_df = results_df[results_df['gene'].isin(sig_genes)]
        print(f"  Kept {len(sig_genes)}/{orig_genes} genes (all ncORFs included for qualifying genes)")
    
    print(f"  Final: {len(results_df)} ncORFs from {results_df['gene'].nunique()} genes")
    print()
    
    # Determine which genes to plot
    if args.genes:
        genes = [g.strip() for g in args.genes.split(',')]
        available_genes = results_df['gene'].unique()
        missing_genes = [g for g in genes if g not in available_genes]
        if missing_genes:
            print(f"Warning: The following genes were not found in filtered results: {', '.join(missing_genes)}")
        genes = [g for g in genes if g in available_genes]
    else:
        genes = sorted(results_df['gene'].unique())
        print(f"Plotting all {len(genes)} genes found in filtered results")
    
    if not genes:
        print("Error: No genes to plot", file=sys.stderr)
        sys.exit(1)
    
    # Print figure size info
    if args.width:
        print(f"Figure size: {args.width} × {args.height} inches (fixed)")
    else:
        print(f"Figure size: auto-scaled width (0.6 × n_groups) × {args.height} inches")
    
    print(f"Will generate SVG, PNG (1200 DPI), and PDF for each gene")
    print(f"Significance levels: * p<0.01, ** p<0.001, *** p<0.0001, **** p<0.00001")
    print()
    
    # Process each gene
    success_count = 0
    for gene in genes:
        print(f"Processing gene: {gene}")
        
        try:
            gene_results = results_df[results_df['gene'] == gene].copy()
            
            if gene_results.empty:
                print(f"  No results for {gene} - skipping")
                print()
                continue
            
            n_sig = (gene_results['p_value'] < 0.01).sum()
            print(f"  Found {len(gene_results)} ncORF(s) for {gene} ({n_sig} significant at p<0.01)")
            
            # Reformat for plotting
            plot_df = reformat_for_half_violin_plot_unique_noncoding(gene_results)
            
            # Generate plot
            plot_single_violin_per_group(
                plot_df,
                title=f"LncRNA {gene}",
                ylabel=args.ylabel,
                output_dir=args.output,
                width=args.width,
                height=args.height
            )
            
            print(f"  Completed {gene}")
            print()
            success_count += 1
            
        except Exception as e:
            print(f"  Error processing {gene}: {e}", file=sys.stderr)
            import traceback
            traceback.print_exc()
            print()
            continue
    
    print(f"Analysis complete! Successfully plotted {success_count}/{len(genes)} gene(s)")


if __name__ == '__main__':
    main()