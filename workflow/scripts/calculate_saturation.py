#!/usr/bin/env python3
"""
Calculate saturation curves for single-cell long read sequencing data.
This is an optimized version that processes the BAM file once and then
performs fast downsampling on the dataframe.
"""

import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import pysam
import os
import time

def parse_args():
    """Create argument parser."""
    parser = argparse.ArgumentParser(description="Calculate saturation curves for single-cell data")
    
    parser.add_argument(
        "--bam",
        required=True,
        help="BAM file with aligned reads containing barcode and UMI in read ID"
    )
    
    parser.add_argument(
        "--gtf",
        required=True,
        help="GTF file for gene annotations"
    )
    
    parser.add_argument(
        "--output_prefix",
        required=True,
        help="Prefix for output files"
    )
    
    parser.add_argument(
        "--sample",
        default="sample",
        help="sample ID/alias"
    )
    
    parser.add_argument(
        "--fractions",
        default="0.01,0.05,0.1,0.25,0.5,0.75,1.0",
        help="Comma-separated list of fractions for downsampling"
    )
    
    parser.add_argument(
        "--max_reads",
        type=int,
        default=10000000,  # Default to 10M reads for speed
        help="Maximum number of reads to process (for speed)"
    )
    
    return parser.parse_args()

def extract_barcode_umi_from_read_id(read_id):
    """Extract barcode and UMI from read ID with format 'read-id_barcode_umi'."""
    parts = read_id.split('_')
    if len(parts) >= 3:
        # Assuming barcode is second-to-last element and UMI is last element
        barcode = parts[-2]
        umi = parts[-1]
        return barcode, umi
    return None, None

def load_bam_to_df(bam_file, max_reads=None):
    """
    Load BAM file directly to a pandas DataFrame containing read_id, barcode, umi, and gene.
    Extract gene information from read alignment position.
    """
    print(f"Loading reads from BAM file: {bam_file}")
    start_time = time.time()
    
    reads_data = []
    processed = 0
    
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam:
            processed += 1
            
            if max_reads and processed > max_reads:
                print(f"Reached maximum reads limit ({max_reads})")
                break
                
            if processed % 100000 == 0:
                print(f"Processed {processed} reads...")
            
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            
            # Extract barcode and UMI from read ID
            read_id = read.query_name
            barcode, umi = extract_barcode_umi_from_read_id(read_id)
            
            if not barcode or not umi:
                continue
            
            # Get gene from read tags or use reference_name as placeholder
            gene = read.get_tag('GN') if read.has_tag('GN') else read.reference_name
            
            reads_data.append({
                'read_id': read_id,
                'barcode': barcode,
                'umi': umi,
                'gene': gene
            })
    
    df = pd.DataFrame(reads_data)
    
    elapsed = time.time() - start_time
    print(f"Loaded {len(df)} reads in {elapsed:.2f} seconds")
    
    # Print dataframe info
    print(f"DataFrame shape: {df.shape}")
    print(f"Number of unique barcodes: {df['barcode'].nunique()}")
    print(f"Number of unique genes: {df['gene'].nunique()}")
    
    return df

def downsample_dataframe(df, fraction):
    """Downsample dataframe of read tags and tabulate genes and UMIs per cell."""
    print(f"Downsampling to {fraction:.2f}")
    
    # Handle empty dataframe or zero fraction
    if df.empty or fraction <= 0:
        return {
            'downsamp_frac': fraction,
            'downsamp_reads': 0,
            'reads_pc': 0,
            'genes_pc': 0,
            'umis_pc': 0,
            'umi_sat': 0,
        }
    
    # Downsample the dataframe
    if fraction < 1.0:
        df_scaled = df.sample(frac=fraction, random_state=42)
    else:
        df_scaled = df
    
    n_reads = len(df_scaled)
    if n_reads == 0:
        return {
            'downsamp_frac': fraction,
            'downsamp_reads': 0,
            'reads_pc': 0,
            'genes_pc': 0,
            'umis_pc': 0,
            'umi_sat': 0,
        }
    
    # Get unique reads, genes, and UMIs per cell
    gb_cell = df_scaled.groupby('barcode')
    
    # Calculate median genes per cell
    genes_per_cell_counts = gb_cell['gene'].apply(lambda x: len(set(x)))
    genes_per_cell = genes_per_cell_counts.median()
    
    # Calculate median UMIs per cell
    umis_per_cell_counts = gb_cell['umi'].apply(lambda x: len(set(x)))
    umis_per_cell = umis_per_cell_counts.median()
    
    # Calculate median reads per cell
    reads_per_cell = gb_cell.size().median()
    
    # Calculate UMI saturation (duplicity)
    n_deduped_reads = df_scaled.drop_duplicates(['gene', 'barcode', 'umi']).shape[0]
    umi_saturation = 1 - (n_deduped_reads / n_reads)
    
    return {
        'downsamp_frac': fraction,
        'downsamp_reads': n_reads,
        'reads_pc': reads_per_cell,
        'genes_pc': genes_per_cell,
        'umis_pc': umis_per_cell,
        'umi_sat': umi_saturation,
    }

def plot_saturation_curves(df, output_prefix, sample_name):
    """Plot saturation curves."""
    # Create figure with subplots
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    
    # Plot reads vs UMIs per cell
    ax = axes[0, 0]
    ax.plot(df['downsamp_reads'], df['umis_pc'], 'o-')
    ax.set_xlabel('Number of Reads')
    ax.set_ylabel('UMIs per Cell (median)')
    ax.set_title('UMIs per Cell vs Reads')
    ax.grid(True, alpha=0.3)
    
    # Plot reads vs Genes per cell
    ax = axes[0, 1]
    ax.plot(df['downsamp_reads'], df['genes_pc'], 'o-')
    ax.set_xlabel('Number of Reads')
    ax.set_ylabel('Genes per Cell (median)')
    ax.set_title('Genes per Cell vs Reads')
    ax.grid(True, alpha=0.3)
    
    # Plot fraction vs UMI saturation
    ax = axes[1, 0]
    ax.plot(df['downsamp_frac'], df['umi_sat'], 'o-')
    ax.set_xlabel('Sampling Fraction')
    ax.set_ylabel('UMI Saturation')
    ax.set_title('UMI Saturation vs Sampling Fraction')
    ax.grid(True, alpha=0.3)
    
    # Plot UMIs vs Genes per cell
    ax = axes[1, 1]
    ax.plot(df['umis_pc'], df['genes_pc'], 'o-')
    ax.set_xlabel('UMIs per Cell (median)')
    ax.set_ylabel('Genes per Cell (median)')
    ax.set_title('Genes per Cell vs UMIs per Cell')
    ax.grid(True, alpha=0.3)
    
    plt.suptitle(f'Saturation Analysis - {sample_name}', fontsize=16)
    plt.tight_layout()
    plt.savefig(f"{output_prefix}_curves.png", dpi=300)
    plt.savefig(f"{output_prefix}_curves.pdf")
    plt.close()

def main():
    """Entry point."""
    args = parse_args()
    
    # Create output directory if it doesn't exist
    os.makedirs(os.path.dirname(args.output_prefix) if os.path.dirname(args.output_prefix) else '.', exist_ok=True)
    
    # Parse fractions
    fractions = [float(f) for f in args.fractions.split(',')]
    
    # Load BAM file to DataFrame (using a maximum read count for speed)
    df = load_bam_to_df(args.bam, args.max_reads)
    
    if df.empty:
        print("No valid reads found. Check BAM file format.")
        # Create empty results file
        pd.DataFrame({
            'downsamp_frac': fractions,
            'downsamp_reads': [0] * len(fractions),
            'reads_pc': [0] * len(fractions),
            'genes_pc': [0] * len(fractions),
            'umis_pc': [0] * len(fractions),
            'umi_sat': [0] * len(fractions),
            'sample': [args.sample] * len(fractions)
        }).to_csv(f"{args.output_prefix}_saturation.tsv", sep='\t', index=False)
        return
    
    # Calculate saturation metrics
    print("Calculating saturation metrics...")
    start_time = time.time()
    
    results = []
    results.append(downsample_dataframe(df, 0.0))  # Add a zero point
    
    for frac in fractions:
        try:
            results.append(downsample_dataframe(df, frac))
        except Exception as e:
            print(f"Error processing fraction {frac}: {str(e)}")
            results.append({
                'downsamp_frac': frac,
                'downsamp_reads': 0,
                'reads_pc': 0,
                'genes_pc': 0,
                'umis_pc': 0,
                'umi_sat': 0,
            })
    
    # Convert to dataframe and add sample column
    results_df = pd.DataFrame(results)
    results_df['sample'] = args.sample
    
    # Save results
    results_df.to_csv(f"{args.output_prefix}.tsv", sep='\t', index=False)
    
    # Plot saturation curves
    plot_saturation_curves(results_df, args.output_prefix, args.sample)
    
    elapsed = time.time() - start_time
    print(f"Saturation calculation completed in {elapsed:.2f} seconds")
    print(f"Results saved to {args.output_prefix}.tsv")
    print(f"Plots saved to {args.output_prefix}_curves.png/pdf")


if __name__ == "__main__":
    main()
    