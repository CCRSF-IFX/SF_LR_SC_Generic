#!/usr/bin/env python3
"""
Generate a transcript-level matrix from featureCounts -R CORE output for long reads in single-cell data.
This script handles the case where a read is assigned to multiple transcripts.
Uses a pickle-compatible approach for multiprocessing with large files.

Usage:
    python transcript_matrix_mp.py -i featureCounts_assignment.txt -o transcript_matrix.tsv

Arguments:
    -i, --input     Input featureCounts assignment file
    -o, --output    Output transcript matrix file
    -s, --strategy  Strategy for handling multi-mapped reads: 'all' (default, count for all transcripts)
                    or 'unique' (only count uniquely mapped reads)
    -p, --processes Number of processes to use (default: number of CPU cores)
    -c, --chunks    Number of chunks to split the file into (default: number of processes)
"""

import argparse
import pandas as pd
import os
import multiprocessing as mp
from collections import defaultdict, Counter
from functools import partial
import tempfile
import pickle
import math
import time

def parse_read_id(read_id):
    """Extract cell barcode and UMI from read ID."""
    parts = read_id.split('_')
    if len(parts) >= 3:
        cell_barcode = parts[-2]
        umi = parts[-1]
        return cell_barcode, umi
    else:
        return None, None

def count_file_lines(filename):
    """Count the number of lines in a file efficiently."""
    print(f"Counting lines in {filename}...")
    count = 0
    with open(filename, 'r') as f:
        for _ in f:
            count += 1
    print(f"Total lines: {count}")
    return count

def get_file_chunks(filename, num_chunks):
    """
    Get the line numbers for each chunk of the file.
    Returns a list of (start_line, end_line) tuples.
    """
    total_lines = count_file_lines(filename)
    chunk_size = math.ceil(total_lines / num_chunks)
    chunks = []
    
    for i in range(num_chunks):
        start_line = i * chunk_size
        end_line = min((i + 1) * chunk_size, total_lines)
        chunks.append((start_line, end_line))
    
    return chunks

def process_chunk(input_file, start_line, end_line, strategy='all'):
    """Process a specific chunk of the input file from start_line to end_line."""
    # Use regular dictionaries instead of defaultdicts with lambdas for pickle compatibility
    unique_umis = {}  # (cell, transcript) -> set of UMIs
    transcripts_set = set()
    cells_set = set()
    
    print(f"Process {os.getpid()}: handling lines {start_line} to {end_line}")
    start_time = time.time()
    
    # Process only our assigned chunk
    with open(input_file, 'r') as f:
        # Skip to our starting line
        for _ in range(start_line):
            next(f, None)
        
        # Process our chunk
        for line_num, line in enumerate(f, start=start_line):
            if line_num >= end_line:
                break
                
            if line_num % 1000000 == 0:
                elapsed = time.time() - start_time
                print(f"Process {os.getpid()}: processed {line_num - start_line} lines ({elapsed:.2f} seconds)")
                
            parts = line.strip().split('\t')
            
            # Skip header or malformed lines
            if len(parts) < 3 or parts[0] == "ReadID":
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
                
            cells_set.add(cell_barcode)
                
            # Get the transcript assignments
            if len(parts) >= 4:
                transcripts = parts[3].split(',')
                
                # Handle based on strategy
                if strategy == 'unique' and len(transcripts) > 1:
                    # Skip multi-mapped reads if strategy is 'unique'
                    continue
                
                for transcript in transcripts:
                    transcripts_set.add(transcript)
                    # Track unique UMIs for each cell-transcript pair
                    key = (cell_barcode, transcript)
                    if key not in unique_umis:
                        unique_umis[key] = set()
                    unique_umis[key].add(umi)
    
    # Convert the tracking dictionary to final counts dict (no defaultdict)
    cell_transcript_counts = {}  # Regular dict for pickle compatibility
    
    for (cell, transcript), umis in unique_umis.items():
        if cell not in cell_transcript_counts:
            cell_transcript_counts[cell] = {}
        cell_transcript_counts[cell][transcript] = len(umis)
    
    # Clean up to save memory before serialization
    del unique_umis
    
    # Save results to a temporary file to avoid memory issues with multiprocessing
    with tempfile.NamedTemporaryFile(delete=False, mode='wb', suffix='.pkl') as f:
        temp_filename = f.name
        pickle.dump((cells_set, transcripts_set, cell_transcript_counts), f)
    
    elapsed = time.time() - start_time
    print(f"Process {os.getpid()}: finished in {elapsed:.2f} seconds. Results in {temp_filename}")
    return temp_filename

def merge_chunk_results(temp_filenames):
    """Merge results from temporary files."""
    all_cells = set()
    all_transcripts = set()
    # Use regular dict instead of defaultdict for pickle compatibility
    merged_counts = {}
    
    print(f"Merging {len(temp_filenames)} result files...")
    
    for i, filename in enumerate(temp_filenames):
        print(f"Loading results from file {i+1}/{len(temp_filenames)}: {filename}")
        with open(filename, 'rb') as f:
            cells, transcripts, counts = pickle.load(f)
            
        all_cells.update(cells)
        all_transcripts.update(transcripts)
        
        for cell, transcript_dict in counts.items():
            if cell not in merged_counts:
                merged_counts[cell] = {}
                
            for transcript, count in transcript_dict.items():
                if transcript in merged_counts[cell]:
                    merged_counts[cell][transcript] += count
                else:
                    merged_counts[cell][transcript] = count
        
        # Delete the temporary file after reading
        try:
            os.unlink(filename)
            print(f"Processed and removed temp file: {filename}")
        except:
            print(f"Warning: Could not remove temp file: {filename}")
    
    return all_cells, all_transcripts, merged_counts

def main():
    parser = argparse.ArgumentParser(description='Generate transcript-level matrix from featureCounts -R CORE output')
    parser.add_argument('-i', '--input', required=True, help='Input featureCounts assignment file')
    parser.add_argument('-o', '--output', required=True, help='Output transcript matrix file')
    parser.add_argument('-s', '--strategy', default='all', choices=['all', 'unique'],
                      help="Strategy for multi-mapped reads: 'all' (count for all transcripts) or 'unique' (only count uniquely mapped reads)")
    parser.add_argument('-p', '--processes', type=int, default=mp.cpu_count(),
                      help=f'Number of processes to use (default: {mp.cpu_count()})')
    parser.add_argument('-c', '--chunks', type=int, default=None,
                      help='Number of chunks to split the file into (default: same as processes)')
    
    args = parser.parse_args()
    
    # Set number of chunks to match processes if not specified
    if args.chunks is None:
        args.chunks = args.processes
    
    print(f"Processing {args.input} using {args.processes} processes with {args.chunks} chunks...")
    
    # Get the line ranges for each chunk
    chunks = get_file_chunks(args.input, args.chunks)
    
    # Create a partial function with fixed parameters
    process_func = partial(process_chunk, 
                           args.input, 
                           strategy=args.strategy)
    
    # Initialize pool and start processing
    print(f"Starting processing pool with {args.processes} workers...")
    pool = mp.Pool(processes=args.processes)
    # Map each chunk's line range to a processor
    temp_filenames = pool.starmap(process_func, chunks)
    
    # Close the pool
    pool.close()
    pool.join()
    
    print("All processes completed, merging results...")
    
    # Merge results from all processes
    all_cells, all_transcripts, transcript_counts = merge_chunk_results(temp_filenames)
    
    print(f"Found {len(all_cells)} cells and {len(all_transcripts)} transcripts")
    
    # Create a transcript-oriented matrix (transcripts as rows, cells as columns)
    print("Creating transcript-by-cell count matrix...")
    # First create a transcript-oriented dictionary
    transcript_cell_counts = {}
    for transcript in all_transcripts:
        transcript_cell_counts[transcript] = {}
        for cell in all_cells:
            # Get the count from the cell-transcript dictionary
            cell_data = transcript_counts.get(cell, {})
            transcript_cell_counts[transcript][cell] = cell_data.get(transcript, 0)
    
    # Create DataFrame with transcripts as rows, cells as columns
    matrix_data = []
    for transcript in all_transcripts:
        row = {'transcript_id': transcript}
        for cell in all_cells:
            row[cell] = transcript_cell_counts[transcript][cell]
        matrix_data.append(row)
    
    # Create the count matrix dataframe
    if matrix_data:
        print("Converting to pandas DataFrame...")
        df = pd.DataFrame(matrix_data)
        df = df.set_index('transcript_id')
        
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
        print(f"Average UMIs per transcript: {total_umis / len(all_transcripts):.2f}")
        
        # Check for empty cells or transcripts
        empty_cells = (df.sum(axis=0) == 0).sum()
        empty_transcripts = (df.sum(axis=1) == 0).sum()
        
        if empty_cells > 0:
            print(f"Warning: {empty_cells} cells have no assigned UMIs")
        if empty_transcripts > 0:
            print(f"Warning: {empty_transcripts} transcripts have no assigned UMIs")
            
        print("Done!")
    else:
        print("No valid data found to create matrix.")

if __name__ == "__main__":
    start_time = time.time()
    main()
    elapsed = time.time() - start_time
    print(f"Total execution time: {elapsed:.2f} seconds")