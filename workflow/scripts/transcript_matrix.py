#!/usr/bin/env python3
"""
Generate a transcript-level matrix from featureCounts -R CORE output for long reads in single-cell data.
This script handles the case where a read is assigned to multiple transcripts.

Usage:
    python generate_transcript_matrix.py -i featureCounts_assignment.txt -o transcript_matrix.tsv

Arguments:
    -i, --input     Input featureCounts assignment file
    -o, --output    Output transcript matrix file
    -s, --strategy  Strategy for handling multi-mapped reads: 'all' (default, count for all transcripts)
                    or 'unique' (only count uniquely mapped reads)
"""

import argparse
import pandas as pd
import re
from collections import defaultdict

def parse_read_id(read_id):

    parts = read_id.split('_')
    if len(parts) >= 3:
        cell_barcode = parts[-2]
        umi = parts[-1]
        return cell_barcode, umi
    else:
        return None, None

def main():
    parser = argparse.ArgumentParser(description='Generate transcript-level matrix from featureCounts -R CORE output')
    parser.add_argument('-i', '--input', required=True, help='Input featureCounts assignment file')
    parser.add_argument('-o', '--output', required=True, help='Output transcript matrix file')
    parser.add_argument('-s', '--strategy', default='all', choices=['all', 'unique'],
                      help="Strategy for multi-mapped reads: 'all' (count for all transcripts) or 'unique' (only count uniquely mapped reads)")
    
    args = parser.parse_args()
    
    # Dictionary to store transcript counts per cell
    transcript_counts = defaultdict(lambda: defaultdict(set))
    
    # Keep track of all transcripts and cells for the matrix
    all_transcripts = set()
    all_cells = set()
    
    print(f"Reading assignments from {args.input}...")
    
    # Read and process the featureCounts assignment file
    with open(args.input, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            
            # Skip header if present
            if parts[0] == "ReadID" or len(parts) < 3:
                continue
                
            read_id = parts[0]
            assignment_status = parts[1]
            
            # Skip unassigned reads
            if assignment_status != "Assigned":
                continue
            
            # Extract cell barcode and UMI
            cell_barcode, umi = parse_read_id(read_id)
            if not cell_barcode or not umi:
                continue
                
            all_cells.add(cell_barcode)
                
            # Get the transcript assignments
            if len(parts) >= 4:
                transcripts = parts[3].split(',')
                
                # Handle based on strategy
                if args.strategy == 'unique' and len(transcripts) > 1:
                    # Skip multi-mapped reads if strategy is 'unique'
                    continue
                
                for transcript in transcripts:
                    all_transcripts.add(transcript)
                    # Store the UMI for this cell-transcript combination
                    transcript_counts[cell_barcode][transcript].add(umi)
    
    print(f"Found {len(all_cells)} cells and {len(all_transcripts)} transcripts")
    
    # Convert the nested dictionary of sets to a proper count matrix
    matrix_data = []
    for cell in all_cells:
        row = {'cell_barcode': cell}
        for transcript in all_transcripts:
            # Count unique UMIs for this cell-transcript combination
            row[transcript] = len(transcript_counts[cell][transcript])
        matrix_data.append(row)
    
    # Create the count matrix dataframe
    if matrix_data:
        df = pd.DataFrame(matrix_data)
        df = df.set_index('cell_barcode')
        
        # Fill NaN with 0
        df = df.fillna(0)
        
        # Convert counts to integers
        for col in df.columns:
            df[col] = df[col].astype(int)
        
        # Save the matrix
        print(f"Saving transcript matrix to {args.output}...")
        df.to_csv(args.output, sep='\t')
        
        # Generate some statistics
        total_umis = df.sum().sum()
        print(f"Total UMIs counted: {total_umis}")
        print(f"Average UMIs per cell: {total_umis / len(all_cells):.2f}")
        
        # Check for empty cells or transcripts
        empty_cells = (df.sum(axis=1) == 0).sum()
        empty_transcripts = (df.sum(axis=0) == 0).sum()
        
        if empty_cells > 0:
            print(f"Warning: {empty_cells} cells have no assigned UMIs")
        if empty_transcripts > 0:
            print(f"Warning: {empty_transcripts} transcripts have no assigned UMIs")
            
        print("Done!")
    else:
        print("No valid data found to create matrix.")

if __name__ == "__main__":
    main()