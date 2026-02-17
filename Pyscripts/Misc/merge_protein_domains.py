#!/usr/bin/env python3
"""
Process ORF annotation files from multiple sources:
- ORF_ID mapping file (price/ribotish)
- SignalP GFF file
- InterProScan TSV file
- DeepTMHMM 3line files
"""

import pandas as pd
import os
import argparse
import sys


def read_orf_file(filepath, flag):
    """
    Read ORF_ID file and filter based on flag.
    
    Args:
        filepath: Path to ORF_ID file
        flag: Either 'price' or 'ribotish'
    
    Returns:
        DataFrame with filtered ORF_IDs and a merge_id column
    """
    df = pd.read_csv(filepath, sep='\t')
    
    if flag == 'price':
        # Drop ribotish column and remove rows with "none" in price column
        df = df.drop('ORF_ID_ribotish', axis=1)
        df = df[df['ORF_ID_price'] != 'none'].copy()
        # Create merge_id for joining with other datasets
        df['merge_id'] = df['ORF_ID_price']
    elif flag == 'ribotish':
        # Drop price column and remove rows with "none" in ribotish column
        df = df.drop('ORF_ID_price', axis=1)
        df = df[df['ORF_ID_ribotish'] != 'none'].copy()
        # Create merge_id for joining with other datasets
        df['merge_id'] = df['ORF_ID_ribotish']
    else:
        raise ValueError("Flag must be either 'price' or 'ribotish'")
    
    return df


def process_signalp_gff(filepath):
    """
    Process SignalP GFF file and return set of ORF_IDs.
    
    Args:
        filepath: Path to SignalP GFF file
    
    Returns:
        Set of ORF_IDs found in the GFF file
    """
    signal_ids = set()
    with open(filepath, 'r') as f:
        for line in f:
            # Skip header lines starting with ##
            if line.startswith('##'):
                continue
            parts = line.strip().split('\t')
            if len(parts) > 0 and parts[0]:
                signal_ids.add(parts[0])
    return signal_ids


def process_interproscan(filepath):
    """
    Process interproscan TSV file.
    
    Args:
        filepath: Path to InterProScan TSV file
    
    Returns:
        DataFrame with ORF_ID and concatenated interproscan_domains
    """
    # Read TSV without header
    df = pd.read_csv(filepath, sep='\t', header=None)
    print(f"  Initial InterProScan dataframe shape after reading: {df.shape}")
    
    # Keep only columns 0 and 5 (1st and 6th)
    df = df[[0, 5]].copy()
    df.columns = ['ORF_ID', 'domain']
    
    # Drop rows with "-" in domain column
    df = df[df['domain'] != '-']
    
    # Drop duplicates
    df = df.drop_duplicates()
    
    # Group by ORF_ID and concatenate domain values with " | "
    df = df.groupby('ORF_ID')['domain'].apply(lambda x: ' | '.join(x)).reset_index()
    df.columns = ['ORF_ID', 'interproscan_domains']
    
    return df


def process_deeptmhmm_directory(dirpath):
    """
    Process all .3line files in directory.
    
    Args:
        dirpath: Path to directory containing .3line files
    
    Returns:
        DataFrame with ORF_ID and deeptmhmm annotations
    """
    results = []
    
    # Find all files ending with .3line
    if not os.path.exists(dirpath):
        print(f"Warning: Directory {dirpath} does not exist")
        return pd.DataFrame(columns=['ORF_ID', 'deepthmhmm'])
    
    for filename in os.listdir(dirpath):
        if filename.endswith('.3line'):
            filepath = os.path.join(dirpath, filename)
            with open(filepath, 'r') as f:
                lines = f.readlines()
            
            # Process in groups of 3 lines
            i = 0
            while i < len(lines):
                if lines[i].startswith('>'):
                    header = lines[i].strip()
                    # Parse header: >ORF_ID | ANNOTATION
                    parts = header.split(' | ')
                    orf_id = parts[0][1:]  # Remove ">"
                    annotation = parts[1].strip() if len(parts) > 1 else ""
                    
                    # Keep only SP+TM, SP, or TM (drop GLOB)
                    if annotation in ['SP+TM', 'SP', 'TM']:
                        results.append({'ORF_ID': orf_id, 'deepthmhmm': annotation})
                    
                    i += 3  # Skip the next 2 lines (sequence and topology)
                else:
                    i += 1
    
    if not results:
        return pd.DataFrame(columns=['ORF_ID', 'deepthmhmm'])
    
    df = pd.DataFrame(results)
    # If there are duplicates, keep first occurrence
    df = df.drop_duplicates(subset=['ORF_ID'], keep='first')
    return df


def main(orf_file, flag, signalp_file, interproscan_file, deeptmhmm_dir, output_file):
    """
    Main processing function to combine all annotation sources.
    
    Args:
        orf_file: Path to ORF_ID file
        flag: Either 'price' or 'ribotish'
        signalp_file: Path to SignalP GFF file
        interproscan_file: Path to InterProScan TSV file
        deeptmhmm_dir: Path to DeepTMHMM directory
        output_file: Path to output file
    """
    
    print("Step 1: Reading and filtering ORF file...")
    df = read_orf_file(orf_file, flag)
    print(f"  Retained {len(df)} rows after filtering")
    print(f"  Dataframe shape: {df.shape}")
    
    print("\nStep 2: Processing SignalP GFF...")
    signal_ids = process_signalp_gff(signalp_file)
    df['signalp6'] = df['merge_id'].apply(lambda x: 'SP' if x in signal_ids else '')
    print(f"  Found {len(signal_ids)} signal peptides")
    print(f"  Matched {(df['signalp6'] == 'SP').sum()} to dataframe")
    print(f"  Dataframe shape after adding signalp6: {df.shape}")
    
    print("\nStep 3: Processing InterProScan...")
    interpro_df = process_interproscan(interproscan_file)
    print(f"  InterProScan dataframe shape: {interpro_df.shape}")
    df = df.merge(interpro_df, left_on='merge_id', right_on='ORF_ID', how='left', suffixes=('', '_interpro'))
    print(f"  Dataframe shape after merge: {df.shape}")
    # Drop the duplicate ORF_ID column from interpro merge
    if 'ORF_ID_interpro' in df.columns:
        df = df.drop('ORF_ID_interpro', axis=1)
    df['interproscan_domains'] = df['interproscan_domains'].fillna('')
    print(f"  Found {len(interpro_df)} unique ORFs with InterProScan domains")
    print(f"  Matched {(df['interproscan_domains'] != '').sum()} to dataframe")
    print(f"  Dataframe shape after cleanup: {df.shape}")
    
    print("\nStep 4: Processing DeepTMHMM directory...")
    deeptmhmm_df = process_deeptmhmm_directory(deeptmhmm_dir)
    print(f"  DeepTMHMM dataframe shape: {deeptmhmm_df.shape}")
    df = df.merge(deeptmhmm_df, left_on='merge_id', right_on='ORF_ID', how='left', suffixes=('', '_deeptm'))
    print(f"  Dataframe shape after merge: {df.shape}")
    # Drop the duplicate ORF_ID column from deeptmhmm merge
    if 'ORF_ID_deeptm' in df.columns:
        df = df.drop('ORF_ID_deeptm', axis=1)
    df['deepthmhmm'] = df['deepthmhmm'].fillna('')
    print(f"  Found {len(deeptmhmm_df)} ORFs with TM/SP annotations")
    print(f"  Matched {(df['deepthmhmm'] != '').sum()} to dataframe")
    print(f"  Dataframe shape after cleanup: {df.shape}")
    
    # Drop the merge_id column as it's no longer needed
    df = df.drop('merge_id', axis=1)
    
    # Save output
    print(f"\nSaving output to {output_file}...")
    df.to_csv(output_file, sep='\t', index=False)
    print(f"Complete! Total rows in output: {len(df)}")
    print(f"\nColumn summary:")
    for col in df.columns:
        non_empty = (df[col] != '').sum() if df[col].dtype == 'object' else len(df)
        print(f"  {col}: {non_empty} non-empty values")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Process ORF annotation files from multiple sources',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  python process_orf_annotations.py orf_ids.txt price signalp.gff interproscan.tsv deeptmhmm_dir/ output.tsv
        """
    )
    parser.add_argument('orf_file', help='Path to ORF_ID file (3 columns: ORF_ID, ORF_ID_price, ORF_ID_ribotish)')
    parser.add_argument('flag', choices=['price', 'ribotish'], help='Flag for filtering (price or ribotish)')
    parser.add_argument('signalp_file', help='Path to SignalP GFF file')
    parser.add_argument('interproscan_file', help='Path to InterProScan TSV file (no header)')
    parser.add_argument('deeptmhmm_dir', help='Path to directory containing DeepTMHMM .3line files')
    parser.add_argument('output_file', help='Path to output TSV file')
    
    args = parser.parse_args()
    
    # Check that input files exist
    for filepath in [args.orf_file, args.signalp_file, args.interproscan_file]:
        if not os.path.exists(filepath):
            print(f"Error: File not found: {filepath}", file=sys.stderr)
            sys.exit(1)
    
    if not os.path.isdir(args.deeptmhmm_dir):
        print(f"Error: Directory not found: {args.deeptmhmm_dir}", file=sys.stderr)
        sys.exit(1)
    
    main(args.orf_file, args.flag, args.signalp_file, args.interproscan_file, 
         args.deeptmhmm_dir, args.output_file)
