#!/usr/bin/env python3
"""
Extract full-length ONT reads from cutadapt_linked.txt output.

This script processes cutadapt linked adapter information and extracts full-length reads
based on adapter matches. It outputs adapter information and full-length read sequences.

Usage:
    python extract_full_length_reads.py --input cutadapt_linked.txt --output full_length_reads.txt [--info_tsv adapter_info.tsv] [--out_fasta full_length.fasta]
"""

import argparse
import os
import sys
from collections import defaultdict

def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description='Extract full-length ONT reads from cutadapt linked output.')
    parser.add_argument('--input', required=True, help='Input cutadapt_linked.txt file')
    parser.add_argument('--output', required=True, help='Output file with list of full-length read IDs')
    parser.add_argument('--info_tsv', help='Output TSV file with detailed adapter information')
    parser.add_argument('--out_fasta', help='Output FASTA file with full-length read sequences')
    parser.add_argument('--tsv_delimiter', default='\t', help='Delimiter for the info TSV file (default: tab)')
    
    return parser.parse_args()

def process_cutadapt_file(input_file):

    read_data = {}
    full_length_sequences = {}
    
    with open(input_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
                
            fields = line.split('\t')
            
            # Skip lines that don't have enough fields
            if len(fields) < 10:
                continue
                
            # Extract read name and adapter information
            read_id = fields[0]
            
            # Check if this is an adapter line
            if fields[3] != '-1':
                # Extract adapter info (columns 0, 3, 4, 5, 14 if available)
                adapter_info = {
                    'errors': fields[3],
                    'start_pos': fields[4],
                    'end_pos': fields[5],
                    'rev_comp': fields[13] if len(fields) > 13 else '0'
                }
                
                # Check if this is adapter 1 or 2 based on the adapter name field
                if ';' in fields[9]:
                    adapter_type = fields[9].split(';')[1]
                    
                    # Initialize read data if needed
                    if read_id not in read_data:
                        read_data[read_id] = {'adapter1': None, 'adapter2': None}
                    
                    # Save adapter info
                    if adapter_type == '1':
                        read_data[read_id]['adapter1'] = adapter_info
                    elif adapter_type == '2':
                        read_data[read_id]['adapter2'] = adapter_info
                        
                        # For adapter 2 (1;2), extract the full-length sequence from column 6
                        # This is the sequence before the adapter
                        if fields[6]:
                            full_length_sequences[read_id] = fields[6]
    
    return read_data, full_length_sequences

def write_read_ids(read_ids, output_file):
    """Write read IDs to output file."""
    with open(output_file, 'w') as f:
        for read_id in sorted(read_ids):
            f.write(f"{read_id}\n")

def write_adapter_info(read_info, output_file, delimiter='\t'):

    with open(output_file, 'w') as f:
        # Write header
        header = [
            "read_id", 
            "adapter1_errors", 
            "adapter1_start_pos", 
            "adapter1_end_pos", 
            "adapter1_rev_comp",
            "adapter2_errors", 
            "adapter2_start_pos", 
            "adapter2_end_pos", 
            "adapter2_rev_comp"
        ]
        f.write(delimiter.join(header) + '\n')
        
        # Write data for each read
        for read_id, info in sorted(read_info.items()):
            # Skip reads that don't have both adapters
            if not info['adapter1'] or not info['adapter2']:
                continue
                
            adapter1 = info['adapter1']
            adapter2 = info['adapter2']
                
            row = [
                read_id,
                adapter1['errors'],
                adapter1['start_pos'],
                adapter1['end_pos'],
                adapter1['rev_comp'],
                adapter2['errors'],
                adapter2['start_pos'],
                adapter2['end_pos'],
                adapter2['rev_comp']
            ]
            f.write(delimiter.join(row) + '\n')

def write_fasta_sequences(sequences, output_file):

    with open(output_file, 'w') as f:
        for read_id, sequence in sorted(sequences.items()):
            f.write(f">{read_id}\n{sequence}\n")

def main():

    args = parse_args()
    
    # Process cutadapt linked output
    read_data, full_length_sequences = process_cutadapt_file(args.input)
    
    # Get list of full-length read IDs (reads with both adapters)
    full_length_reads = []
    for read_id, info in read_data.items():
        if info['adapter1'] and info['adapter2'] and read_id in full_length_sequences:
            full_length_reads.append(read_id)
    
    print(f"Total reads processed: {len(read_data)}")
    print(f"Full-length reads identified: {len(full_length_reads)}")
    
    # Write read IDs to output file
    write_read_ids(full_length_reads, args.output)
    print(f"Full-length read IDs written to: {args.output}")
    
    # Write adapter information if requested
    if args.info_tsv:
        write_adapter_info(read_data, args.info_tsv, args.tsv_delimiter)
        print(f"Adapter information written to: {args.info_tsv}")
    
    # Write full-length sequences if requested
    if args.out_fasta:
        # Filter sequences to only include full-length reads
        full_length_seqs = {read_id: full_length_sequences[read_id] 
                          for read_id in full_length_reads 
                          if read_id in full_length_sequences}
        
        write_fasta_sequences(full_length_seqs, args.out_fasta)
        print(f"Full-length sequences written to: {args.out_fasta}")

if __name__ == "__main__":
    main()