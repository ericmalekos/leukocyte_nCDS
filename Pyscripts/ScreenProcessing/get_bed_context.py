#!/usr/bin/env python3
import argparse
import pandas as pd
import sys
from Bio import SeqIO
from Bio.Seq import Seq

# --- Utility Functions ---

def load_fasta(fasta_file):
    """Loads the genomic FASTA file using Biopython's SeqIO."""
    print(f"Loading FASTA file: {fasta_file} using Biopython...")
    try:
        # Load the entire FASTA into a dictionary mapping chromosome ID to SeqRecord
        genome = SeqIO.to_dict(SeqIO.parse(fasta_file, "fasta"))
        
        if not genome:
             raise ValueError("FASTA file loaded successfully but appears to be empty.")
        print(f"FASTA loaded. Found sequences for {len(genome)} chromosomes.")
        return genome

    except FileNotFoundError:
        print(f"Error: FASTA file '{fasta_file}' not found.", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error parsing FASTA file: {e}", file=sys.stderr)
        sys.exit(1)

# NOTE: The check_non_negative function has been removed to allow negative inputs
# which result in sequence contraction.

# --- Main Logic ---

def extract_contexts(bed_file, fasta_file, output_file, five_prime_add, three_prime_add):
    """
    Processes the BED-like file and extracts sgRNA contexts, plus user-defined
    5' and 3' extensions (or contractions), respecting the guide strand using Biopython.
    """
    genome = load_fasta(fasta_file)
    
    # 1. Load the BED-like file
    try:
        # Use columns 0-5: chrom, start, end, sgRNA_ID, score, strand
        df = pd.read_csv(bed_file, sep='\t', header=None, 
                         names=['chrom', 'start', 'end', 'sgRNA_ID', 'score', 'strand'],
                         usecols=[0, 1, 2, 3, 4, 5], dtype={'chrom': str})
    except Exception as e:
        print(f"Error loading BED file. Ensure it is tab-separated and includes the strand in column 6: {e}", file=sys.stderr)
        sys.exit(1)

    print(f"Processing {len(df)} sgRNAs...")
    
    results = []
    
    for index, row in df.iterrows():
        chrom = row['chrom']
        strand = row['strand']
        sgRNA_ID = row['sgRNA_ID']
        
        # CORE LENGTH is now dynamically calculated from the BED coordinates (0-based, half-open)
        core_length = row['end'] - row['start']
        
        if chrom not in genome:
            print(f"Warning: Chromosome '{chrom}' not found in FASTA for {sgRNA_ID}. Skipping.", file=sys.stderr)
            continue
            
        chrom_sequence = genome[chrom].seq
        context = "ERROR" # Default to error
        
        # Initialize variables for boundary check
        extract_start, extract_end = -1, -1

        if strand == '+':
            # --- FORWARD STRAND ---
            # extract_start: start - extension (negative extension causes contraction)
            extract_start = row['start'] - five_prime_add
            # extract_end: end + extension (negative extension causes contraction)
            extract_end = row['end'] + three_prime_add
            
        elif strand == '-':
            # --- REVERSE STRAND ---
            # 5' extension on guide is 3' subtraction on forward coordinates.
            # 3' extension on guide is 5' subtraction on forward coordinates.
            
            # Forward start: Start of core - 3' extension (using three_prime_add)
            extract_start = row['start'] - three_prime_add
            # Forward end: End of core + 5' extension (using five_prime_add)
            extract_end = row['end'] + five_prime_add
            
        else:
            print(f"Warning: Invalid strand ('{strand}') for {sgRNA_ID}. Skipping.", file=sys.stderr)
            continue
            
        # --- NEW VALIDATION: Check for invalid extraction interval ---
        if extract_start < 0:
            print(f"Warning: {sgRNA_ID} on {chrom} has out-of-bounds start coordinate ({extract_start}). Skipping.", file=sys.stderr)
            continue

        if extract_start >= extract_end:
            print(f"Warning: {sgRNA_ID} resulted in zero or negative length sequence (start={extract_start}, end={extract_end}). Skipping.", file=sys.stderr)
            continue

        if extract_end > len(chrom_sequence):
            print(f"Warning: Coordinates {extract_end} out of bounds for {chrom}. Skipping.", file=sys.stderr)
            continue
        # -----------------------------------------------------------

        # Slice the sequence
        extracted_seq = chrom_sequence[extract_start:extract_end]

        if strand == '-':
            # Reverse complement the result for the reverse strand guide's 5'->3' sequence
            context = str(extracted_seq.reverse_complement().upper())
        else: # strand == '+'
            context = str(extracted_seq.upper())
            
        # 4. Format the output
        results.append({
            'chrom': chrom, 
            'start': row['start'], 
            'end': row['end'], 
            'sgRNA_ID': sgRNA_ID, 
            'strand': strand,
            'context': context
        })


    # 5. Write the output file
    output_df = pd.DataFrame(results)
    
    # Ensure the output matches the requested format
    output_df = output_df[['chrom', 'start', 'end', 'sgRNA_ID', 'strand', 'context']]
    output_df.to_csv(output_file, sep='\t', index=False)
    
    print(f"\nSuccessfully extracted {len(results)} contexts.")
    print(f"Output saved to {output_file} in custom context format.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Extracts sgRNA target sequences (core defined by BED, plus optional context) from a FASTA file. Allows negative extension values to contract the sequence."
    )
    parser.add_argument('bed_file', help='Input file (tab-separated) with columns: chrom, start, end, sgRNA_ID, score, strand.')
    parser.add_argument('fasta_file', help='Reference genome FASTA file (.fa).')
    parser.add_argument('output_file', help='Path for the output file (tab-separated).')
    
    # Now use type=int to allow negative values for contraction
    parser.add_argument('--5prime', type=int, default=0, help='Number of nucleotides to add 5-prime of the core sequence (positive) or subtract (negative). Default: 0.', dest='five_prime')
    parser.add_argument('--3prime', type=int, default=0, help='Number of nucleotides to add 3-prime of the core sequence (positive) or subtract (negative). Default: 0.', dest='three_prime')

    args = parser.parse_args()
    extract_contexts(args.bed_file, args.fasta_file, args.output_file, args.five_prime, args.three_prime)
