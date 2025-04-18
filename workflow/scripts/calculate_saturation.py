#!/usr/bin/env python3
"""
Calculate saturation curves for single-cell long read sequencing data.

This script generates saturation metrics by downsampling reads at various
fractions and calculating genes per cell, UMIs per cell, and UMI saturation.
"""

import os
import sys
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import pysam
from collections import defaultdict
import random
import re

def parse_args():
    """Create argument parser."""
    parser = argparse.ArgumentParser(description="Calculate saturation curves for single-cell data")
    
    parser.add_argument(
        "--bam",
        required=True,
        help="BAM file with aligned reads containing barcode and UMI in read ID (format: read-id_barcode_umi)"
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
        help="Sample ID/alias"
    )
    
    parser.add_argument(
        "--fractions",
        default="0.01,0.02,0.03,0.04,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0",
        help="Comma-separated list of fractions for downsampling"
    )
    
    return parser.parse_args()


def load_gene_positions(gtf_file):
    """Load gene positions from GTF file."""
    print(f"Loading gene positions from {gtf_file}...")
    gene_positions = {}
    
    with open(gtf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('\t')
            if len(fields) < 9 or fields[2] != 'gene':
                continue
            
            chrom = fields[0]
            start = int(fields[3])
            end = int(fields[4])
            strand = fields[6]
            
            attr_dict = {}
            for attr in fields[8].split(';'):
                attr = attr.strip()
                if not attr:
                    continue
                
                if '=' in attr:
                    key, value = attr.split('=', 1)
                elif ' ' in attr:
                    key, value = attr.split(' ', 1)
                    value = value.strip('"')
                else:
                    continue
                
                attr_dict[key] = value
            
            gene_id = attr_dict.get('gene_id', '').split('.')[0]
            if not gene_id:
                continue
            
            gene_positions[(chrom, start, end, strand)] = gene_id
    
    print(f"Loaded {len(gene_positions)} genes")
    return gene_positions


def extract_barcode_umi_from_read_id(read_id):
    """Extract barcode and UMI from read ID with format 'read-id_barcode_umi'."""
    parts = read_id.split('_')
    if len(parts) >= 3:
        barcode = parts[-2]
        umi = parts[-1]
        return barcode, umi
    return None, None


def assign_reads_to_genes(bam_file, gene_positions):
    """Assign reads to genes based on alignment position."""
    print(f"Processing BAM file: {bam_file}")
    read_tags = []
    
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        total_reads = 0
        assigned_reads = 0
        skipped_no_barcode = 0
        
        for read in bam:
            total_reads += 1
            if total_reads % 100000 == 0:
                print(f"Processed {total_reads} reads, assigned {assigned_reads}, skipped {skipped_no_barcode}")
            
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            
            # Extract barcode and UMI from read ID
            read_id = read.query_name
            barcode, umi = extract_barcode_umi_from_read_id(read_id)
            
            if not barcode or not umi:
                skipped_no_barcode += 1
                if total_reads % 1000000 == 0:
                    print(f"Skipped read without barcode/UMI: {read_id}")
                continue
            
            # Find overlapping gene
            chrom = read.reference_name
            read_start = read.reference_start
            read_end = read.reference_end or read_start + 1
            
            assigned = False
            for (gene_chrom, gene_start, gene_end, gene_strand), gene_id in gene_positions.items():
                if chrom == gene_chrom and max(read_start, gene_start) < min(read_end, gene_end):
                    read_tags.append({
                        'read_id': read_id,
                        'barcode': barcode,
                        'umi': umi,
                        'gene': gene_id
                    })
                    assigned_reads += 1
                    assigned = True
                    break
            
            if not assigned and total_reads % 1000000 == 0:
                print(f"Could not assign read {read_id} at {chrom}:{read_start}-{read_end}")
    
    print(f"Total reads: {total_reads}, Assigned to genes: {assigned_reads}, No barcode/UMI: {skipped_no_barcode}")
    
    # Convert to DataFrame
    df = pd.DataFrame(read_tags)
    
    # Debug: Print column names and row count
    print(f"DataFrame columns: {df.columns.tolist()}")
    print(f"DataFrame shape: {df.shape}")
    
    if df.empty:
        print("WARNING: No reads could be assigned to genes. Please check your BAM file and GTF annotations.")
        # Create a minimal dataframe with the expected columns to avoid errors
        df = pd.DataFrame(columns=['read_id', 'barcode', 'umi', 'gene'])
    
    return df


def downsample_dataframe(df, fraction):
    """Downsample dataframe of read tags and tabulate genes and UMIs per cell."""
    print(f"Downsampling to {fraction:.2f}")
    
    # Handle empty dataframe case
    if df.empty:
        return {
            'downsamp_frac': fraction,
            'downsamp_reads': 0,
            'reads_pc': 0,
            'genes_pc': 0,
            'umis_pc': 0,
            'umi_sat': 0,
        }
    
    if fraction <= 0:
        # Return zeros for fraction 0
        return {
            'downsamp_frac': 0,
            'downsamp_reads': 0,
            'reads_pc': 0,
            'genes_pc': 0,
            'umis_pc': 0,
            'umi_sat': 0,
        }
    
    if fraction < 1.0:
        df_scaled = df.sample(frac=fraction, random_state=42)
    else:
        df_scaled = df
    
    n_reads = len(df_scaled)
    
    # Handle empty downsampled dataframe
    if n_reads == 0:
        return {
            'downsamp_frac': fraction,
            'downsamp_reads': 0,
            'reads_pc': 0,
            'genes_pc': 0,
            'umis_pc': 0,
            'umi_sat': 0,
        }
    
    # Get the unique number of reads, genes and UMIs per cell barcode
    cell_stats = df_scaled.groupby('barcode').agg({
        'read_id': 'count',
        'gene': lambda x: len(set(x)),
        'umi': lambda x: len(set(x))
    })
    
    reads_per_cell = cell_stats['read_id'].median()
    genes_per_cell = cell_stats['gene'].median()
    umis_per_cell = cell_stats['umi'].median()
    
    # Calculate UMI saturation (duplicity rate)
    deduped_df = df_scaled.drop_duplicates(['gene', 'barcode', 'umi'])
    n_deduped_reads = len(deduped_df)
    
    if n_reads < 1:
        umi_saturation = 0
    else:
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
    plt.savefig(f"{output_prefix}_saturation_curves.png", dpi=300)
    plt.savefig(f"{output_prefix}_saturation_curves.pdf")
    plt.close()


def main():
    """Entry point."""
    args = parse_args()
    
    # Parse fractions
    fractions = [float(f) for f in args.fractions.split(',')]
    
    # Load gene positions
    gene_positions = load_gene_positions(args.gtf)
    
    # Process BAM file to get read_id, gene, barcode, and UMI information
    df = assign_reads_to_genes(args.bam, gene_positions)
    
    # Calculate saturation at different fractions
    results = []
    # Don't add a zero point if df is empty
    if not df.empty:
        results.append({'downsamp_frac': 0, 'downsamp_reads': 0, 'reads_pc': 0, 'genes_pc': 0, 'umis_pc': 0, 'umi_sat': 0})
    
    for frac in fractions:
        try:
            results.append(downsample_dataframe(df, frac))
        except Exception as e:
            print(f"Error processing fraction {frac}: {str(e)}")
            # Add a placeholder with the fraction
            results.append({'downsamp_frac': frac, 'downsamp_reads': 0, 'reads_pc': 0, 'genes_pc': 0, 'umis_pc': 0, 'umi_sat': 0})
    
    # Convert to dataframe and add sample column
    results_df = pd.DataFrame(results)
    results_df['sample'] = args.sample
    
    # Save results
    results_df.to_csv(f"{args.output_prefix}_saturation.tsv", sep='\t', index=False)
    
    # Plot saturation curves if we have data
    if not df.empty:
        try:
            plot_saturation_curves(results_df, args.output_prefix, args.sample)
            print(f"Plots saved to {args.output_prefix}_saturation_curves.png/pdf")
        except Exception as e:
            print(f"Error generating plots: {str(e)}")
    else:
        print("No data available for plotting")
    
    print(f"Saturation calculation completed for {args.sample}")
    print(f"Results saved to {args.output_prefix}_saturation.tsv")


if __name__ == "__main__":
    main()
    