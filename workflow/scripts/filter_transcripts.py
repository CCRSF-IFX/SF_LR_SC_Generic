#!/usr/bin/env python3
"""
Filter a transcript-level matrix to remove low-expressed transcripts.
The input matrix should have transcripts as rows and cells as columns.

Usage:
    python filter_transcript_matrix.py -i transcript_matrix.tsv -o filtered_matrix.tsv -m 10 -c 3

Arguments:
    -i, --input      Input transcript matrix file (transcripts as rows, cells as columns)
    -o, --output     Output filtered matrix file
    -m, --min_umi    Minimum total UMI count across all cells (default: 10)
    -c, --min_cells  Minimum number of cells a transcript must be detected in (default: 3)
    -p, --percent    Keep top p percent of transcripts by expression (default: 100, i.e., no percentage filter)
    -g, --gtf        Optional GTF file to prioritize transcripts based on class codes
"""

import argparse
import pandas as pd
import numpy as np
import re
import sys

def load_transcript_support(gtf_file):

    if not gtf_file:
        return None
        
    print(f"Loading transcript support information from {gtf_file}...")
    transcript_support = {}
    
    try:
        with open(gtf_file, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                    
                fields = line.strip().split('\t')
                if len(fields) < 9:
                    continue
                    
                # Extract attributes
                attributes = fields[8]
                
                # Extract transcript_id
                transcript_id_match = re.search(r'transcript_id "([^"]+)"', attributes)
                if not transcript_id_match:
                    continue
                transcript_id = transcript_id_match.group(1)
                
                # Extract class_code if available
                class_code_match = re.search(r'class_code "([^"]+)"', attributes)
                if class_code_match:
                    class_code = class_code_match.group(1)
                    transcript_support[transcript_id] = class_code
        
        print(f"Loaded support information for {len(transcript_support)} transcripts")
        return transcript_support
    except Exception as e:
        print(f"Error loading GTF file: {e}")
        return None

def main():
    parser = argparse.ArgumentParser(description='Filter transcript-level matrix')
    parser.add_argument('-i', '--input', required=True, help='Input transcript matrix file')
    parser.add_argument('-o', '--output', required=True, help='Output filtered matrix file')
    parser.add_argument('-m', '--min_umi', type=int, default=10, help='Minimum total UMI count (default: 10)')
    parser.add_argument('-c', '--min_cells', type=int, default=3, help='Minimum number of cells (default: 3)')
    parser.add_argument('-p', '--percent', type=float, default=100, 
                        help='Keep top p percent of transcripts by expression (default: 100, i.e., no filter)')
    parser.add_argument('-g', '--gtf', help='Optional GTF file to prioritize transcripts based on class codes')
    
    args = parser.parse_args()
    
    print(f"Reading transcript matrix from {args.input}...")
    try:
        # Read the transcript matrix
        matrix = pd.read_csv(args.input, sep='\t', index_col=0)
        
        # Check the matrix format and provide information
        num_rows, num_cols = matrix.shape
        print(f"Matrix dimensions: {num_rows} rows × {num_cols} columns")
        print(f"Row index name: {matrix.index.name}")
        
        # Confirm matrix is in the correct format (transcripts as rows, cells as columns)
        original_transcripts = num_rows
        original_cells = num_cols
        original_nonzero = (matrix > 0).sum().sum()
        
        print(f"Original matrix: {original_transcripts} transcripts × {original_cells} cells")
        print(f"Total non-zero entries: {original_nonzero}")
        
        # Filter by minimum UMI count (sum across each row)
        umi_counts = matrix.sum(axis=1)
        passing_umi = umi_counts[umi_counts >= args.min_umi]
        
        print(f"Transcripts with at least {args.min_umi} UMIs: {len(passing_umi)} / {original_transcripts}")
        
        # Filter by minimum cell count (non-zero values across each row)
        cell_counts = (matrix > 0).sum(axis=1)
        passing_cells = cell_counts[cell_counts >= args.min_cells]
        
        print(f"Transcripts detected in at least {args.min_cells} cells: {len(passing_cells)} / {original_transcripts}")
        
        # Combined filtering
        passing_combined = set(passing_umi.index) & set(passing_cells.index)
        
        print(f"Transcripts passing both filters: {len(passing_combined)} / {original_transcripts}")
        
        # Apply percentage filter if specified
        if args.percent < 100:
            transcripts_by_expression = umi_counts.sort_values(ascending=False)
            keep_count = int(len(transcripts_by_expression) * args.percent / 100)
            top_transcripts = set(transcripts_by_expression.head(keep_count).index)
            passing_combined = passing_combined & top_transcripts
            print(f"After keeping top {args.percent}% by expression: {len(passing_combined)} transcripts")
        
        # Load transcript support from GTF if provided
        transcript_support = load_transcript_support(args.gtf)
        
        # If we have support information, output statistics on class codes
        if transcript_support:
            # Count transcripts by class code
            class_code_counts = {}
            for transcript in passing_combined:
                if transcript in transcript_support:
                    code = transcript_support[transcript]
                    if code not in class_code_counts:
                        class_code_counts[code] = 0
                    class_code_counts[code] += 1
            
            print("\nTranscript class code distribution:")
            print("---------------------------------")
            for code, count in sorted(class_code_counts.items()):
                print(f"  Class '{code}': {count} transcripts")
        
        # Filter the matrix to keep only the passing transcripts
        filtered_matrix = matrix.loc[list(passing_combined), :]
        
        # Remove empty cells (columns with no counts)
        non_empty_cells = filtered_matrix.sum(axis=0) > 0
        filtered_matrix = filtered_matrix.loc[:, non_empty_cells]
        
        print(f"\nFiltered matrix: {filtered_matrix.shape[0]} transcripts × {filtered_matrix.shape[1]} cells")
        print(f"Total non-zero entries: {(filtered_matrix > 0).sum().sum()}")
        
        if filtered_matrix.shape[0] == 0 or filtered_matrix.shape[1] == 0:
            print("WARNING: Filtered matrix is empty! Consider relaxing filtering criteria.")
            sys.exit(1)
        
        # Save the filtered matrix
        print(f"Saving filtered matrix to {args.output}...")
        filtered_matrix.to_csv(args.output, sep='\t')
        
        # Calculate reduction statistics
        reduction_pct = 100 * (1 - (filtered_matrix.shape[0] / original_transcripts))
        print(f"Reduced transcript count by {reduction_pct:.1f}%")
        
        cell_reduction_pct = 100 * (1 - (filtered_matrix.shape[1] / original_cells))
        if cell_reduction_pct > 0:
            print(f"Removed {cell_reduction_pct:.1f}% of cells (columns) that had no counts after filtering")
        
        print("Done!")
        
    except Exception as e:
        print(f"Error processing matrix: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()