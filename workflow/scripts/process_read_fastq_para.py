#!/usr/bin/env python3
"""
Extract reads from cutadapt_linked.txt output with modified criteria.

This script processes cutadapt linked adapter information and extracts reads
based on adapter matches for both ONT and PacBio data. It outputs adapter information and read sequences without
attaching barcode/UMI to read names, and also outputs reads with only one primer or no primer.

Usage:
    python optimized_script.py --input cutadapt_linked.txt --output processed_reads.txt --platform [ont|pacbio] [--info_tsv adapter_info.tsv] [--out_fastq processed_reads.fastq] [--single_primer_output single_primer_reads.txt] [--no_primer_output no_primer_reads.txt] [--chunk_size 750000] [--threads 36] [--buffer_size 8388608]
"""

import argparse
import os
import sys
from collections import defaultdict
import multiprocessing as mp
import io
import gzip
from itertools import islice

def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description='Process ONT or PacBio reads from cutadapt linked output with modified criteria.')
    parser.add_argument('--input', required=True, help='Input cutadapt_linked.txt file')
    parser.add_argument('--output', required=True, help='Output file with list of full-length read IDs and barcode/UMI info')
    parser.add_argument('--info_tsv', help='Output TSV file with detailed adapter information')
    parser.add_argument('--out_fastq', help='Output FASTQ file with reads (barcode/UMI NOT added to read IDs)')
    parser.add_argument('--single_primer_output', help='Output file with read IDs that have only one primer')
    parser.add_argument('--no_primer_output', help='Output file with read IDs that have no primers')
    parser.add_argument('--tsv_delimiter', default='\t', help='Delimiter for the info TSV file (default: tab)')
    parser.add_argument('--separate_fastq', action='store_true', help='Output separate FASTQ files for full-length, single-primer, and no-primer reads')
    parser.add_argument('--chunk_size', type=int, default=100000, help='Number of lines to process in each chunk (default: 100000)')
    parser.add_argument('--threads', type=int, default=mp.cpu_count(), help=f'Number of threads to use (default: {mp.cpu_count()})')
    parser.add_argument('--buffer_size', type=int, default=8192, help='Buffer size for file operations (default: 8192)')
    parser.add_argument('--platform', choices=['ont', 'pacbio'], required=True, help='Sequencing platform: "ont" for Oxford Nanopore or "pacbio" for PacBio')
    
    return parser.parse_args()

def open_file(filename, mode='r', buffer_size=8192):
    """Open a file, automatically handling gzipped files."""
    if filename.endswith('.gz'):
        return gzip.open(filename, mode+'t', buffer_size)
    return open(filename, mode, buffering=buffer_size)

def process_chunk(chunk_lines, platform='ont'):
    """Process a chunk of lines from the cutadapt output file.
    
    Args:
        chunk_lines: List of lines to process
        platform: Either 'ont' for Oxford Nanopore or 'pacbio' for PacBio
    """
    chunk_read_data = {}
    chunk_full_length_data = {}
    chunk_barcode_umi_data = {}
    chunk_single_primer_reads = set()
    chunk_no_primer_reads = set()
    
    adapter1_sequences = {}
    
    # Calculate column offset based on platform
    # ONT read IDs take up 3 columns, PacBio read IDs take up 1 column
    column_offset = 0 if platform == 'ont' else -2
    
    for line in chunk_lines:
        line = line.strip()
        if not line:
            continue
            
        fields = line.split('\t')
        
        # Skip lines that don't have enough fields
        if len(fields) < (10 if platform == 'ont' else 8):
            continue
            
        # Extract read name
        read_id = fields[0]
        
        # Initialize read data if needed
        if read_id not in chunk_read_data:
            chunk_read_data[read_id] = {'adapter1': None, 'adapter2': None}
            
        # Get field indices with appropriate offset for the platform
        error_idx = 3 + column_offset
        start_pos_idx = 4 + column_offset
        end_pos_idx = 5 + column_offset
        seq_before_idx = 6 + column_offset
        seq_after_idx = 8 + column_offset
        adapter_name_idx = 9 + column_offset
        quality_idx1 = 10 + column_offset
        quality_idx2 = 11 + column_offset
        rev_comp_idx = 13 + column_offset
        
        # Check if this is an adapter line or a no-primer line
        if error_idx < len(fields) and fields[error_idx] == '-1':
            # This is a read with no primer match
            if seq_before_idx < len(fields) and fields[seq_before_idx]:  # Sequence before where adapter would be
                sequence = fields[seq_before_idx]
                
                # Extract quality scores if available
                quality = ""
                if quality_idx1 < len(fields) and fields[quality_idx1]:
                    quality = fields[quality_idx1]
                elif quality_idx2 < len(fields) and fields[quality_idx2]:
                    quality = fields[quality_idx2]
                    
                chunk_full_length_data[read_id] = {
                    'sequence': sequence,
                    'quality': quality
                }
            
            # Add to the set of no-match reads
            chunk_no_primer_reads.add(read_id)
        else:
            # Extract adapter info
            adapter_info = {
                'errors': fields[error_idx] if error_idx < len(fields) else '',
                'start_pos': fields[start_pos_idx] if start_pos_idx < len(fields) else '',
                'end_pos': fields[end_pos_idx] if end_pos_idx < len(fields) else '',
                'rev_comp': fields[rev_comp_idx] if rev_comp_idx < len(fields) else '0'
            }
            
            # Check if this is adapter 1 or 2 based on the adapter name field
            if adapter_name_idx < len(fields) and ';' in fields[adapter_name_idx]:
                adapter_type = fields[adapter_name_idx].split(';')[1]
                
                # Save adapter info
                if adapter_type == '1':
                    chunk_read_data[read_id]['adapter1'] = adapter_info
                    
                    # Save the sequence after adapter 1 - this contains the barcode and UMI
                    if seq_after_idx < len(fields) and fields[seq_after_idx]:  # Column 8 is the sequence after adapter
                        adapter1_sequences[read_id] = fields[seq_after_idx]
                        
                elif adapter_type == '2':
                    chunk_read_data[read_id]['adapter2'] = adapter_info
                    
                    # For adapter 2 (1;2), extract the full-length sequence and quality
                    if seq_before_idx < len(fields) and fields[seq_before_idx]:  # Sequence before the adapter
                        sequence = fields[seq_before_idx]
                        
                        # Extract quality scores if available
                        quality = ""
                        if quality_idx1 < len(fields) and fields[quality_idx1]:
                            quality = fields[quality_idx1]
                        elif quality_idx2 < len(fields) and fields[quality_idx2]:
                            quality = fields[quality_idx2]
                            
                        chunk_full_length_data[read_id] = {
                            'sequence': sequence,
                            'quality': quality
                        }

    # Process adapter1 sequences to extract barcodes and UMIs
    for read_id, sequence in adapter1_sequences.items():
        cell_barcode = ""
        umi = ""
        has_polyT = 0
        
        if len(sequence) >= 28:  # Need at least 16bp + 12bp
            cell_barcode = sequence[:16]
            umi = sequence[16:28]
            
            # Check for polyT (at least 10 T's in a stretch of 15 bases after barcode+UMI)
            if len(sequence) > 28:
                polyT_region = sequence[28:min(43, len(sequence))]
                t_count = polyT_region.count('T')
                if t_count >= 10:  # Consider it polyT if at least 10 T's in 15 bases
                    has_polyT = 1
        else:
            # Handle case where sequence is too short
            cell_barcode = sequence[:min(16, len(sequence))]
            umi = sequence[16:min(28, len(sequence))] if len(sequence) > 16 else ""
        
        chunk_barcode_umi_data[read_id] = {
            'cell_barcode': cell_barcode,
            'umi': umi,
            'has_polyT': has_polyT
        }
    
    # Identify reads with only one primer
    for read_id, info in chunk_read_data.items():
        if info['adapter1'] and not info['adapter2']:
            chunk_single_primer_reads.add(read_id)
        elif not info['adapter1'] and info['adapter2']:
            chunk_single_primer_reads.add(read_id)
    
    # Identify no-primer reads as those with no adapter matches
    for read_id, info in chunk_read_data.items():
        if not info['adapter1'] and not info['adapter2'] and read_id not in chunk_no_primer_reads:
            chunk_no_primer_reads.add(read_id)
    
    return {
        'read_data': chunk_read_data,
        'full_length_data': chunk_full_length_data,
        'barcode_umi_data': chunk_barcode_umi_data,
        'single_primer_reads': chunk_single_primer_reads,
        'no_primer_reads': chunk_no_primer_reads
    }

def process_cutadapt_file_parallel(input_file, platform='ont', chunk_size=100000, threads=mp.cpu_count(), buffer_size=8192):
    """Process cutadapt linked output using parallel processing.
    
    Args:
        input_file: Path to the cutadapt_linked.txt file
        platform: Either 'ont' for Oxford Nanopore or 'pacbio' for PacBio
        chunk_size: Number of lines to process in each chunk
        threads: Number of threads to use
        buffer_size: Buffer size for file operations
    """
    print(f"Reading cutadapt file: {input_file}")
    print(f"Processing as {platform.upper()} data")
    
    # Check if file exists and is readable
    if not os.path.isfile(input_file):
        print(f"ERROR: Input file '{input_file}' does not exist!")
        sys.exit(1)
        
    # Check file size to make sure it's not empty
    file_size = os.path.getsize(input_file)
    if file_size == 0:
        print(f"WARNING: Input file '{input_file}' is empty!")
        return {}, {}, {}, [], []
    
    # Process file in chunks using multiprocessing
    read_data = {}
    full_length_data = {}
    barcode_umi_data = {}
    single_primer_reads = set()
    no_primer_reads = set()
    
    # Create a pool of workers
    pool = mp.Pool(threads)
    results = []
    
    # Read and process chunks
    with open_file(input_file, 'r', buffer_size) as f:
        while True:
            chunk = list(islice(f, chunk_size))
            if not chunk:
                break
            
            # Submit chunk for processing with platform info
            results.append(pool.apply_async(process_chunk, (chunk, platform)))
    
    # Close the pool and wait for all workers to finish
    pool.close()
    pool.join()
    
    # Merge results from all chunks
    for result in results:
        chunk_result = result.get()
        read_data.update(chunk_result['read_data'])
        full_length_data.update(chunk_result['full_length_data'])
        barcode_umi_data.update(chunk_result['barcode_umi_data'])
        single_primer_reads.update(chunk_result['single_primer_reads'])
        no_primer_reads.update(chunk_result['no_primer_reads'])
    
    # Convert sets to lists
    single_primer_reads_list = list(single_primer_reads)
    no_primer_reads_list = list(no_primer_reads)
    
    return read_data, full_length_data, barcode_umi_data, single_primer_reads_list, no_primer_reads_list

def write_read_ids_with_barcode_umi(read_ids, barcode_umi_data, output_file, buffer_size=8192):
    """Write read IDs with barcode and UMI information."""
    with open_file(output_file, 'w', buffer_size) as f:
        # Write header
        f.write("read_id\tcell_barcode\tumi\thas_polyT\n")
        
        # Prepare all lines in memory before writing
        lines = []
        for read_id in sorted(read_ids):
            if read_id in barcode_umi_data:
                cell_barcode = barcode_umi_data[read_id]['cell_barcode']
                umi = barcode_umi_data[read_id]['umi']
                has_polyT = str(barcode_umi_data[read_id]['has_polyT'])
            else:
                cell_barcode = ""
                umi = ""
                has_polyT = "0"
                
            lines.append(f"{read_id}\t{cell_barcode}\t{umi}\t{has_polyT}\n")
        
        # Write all lines at once
        f.writelines(lines)

def write_read_ids(read_ids, output_file, buffer_size=8192):
    """Write read IDs to a file."""
    with open_file(output_file, 'w', buffer_size) as f:
        # Write header
        f.write("read_id\n")
        
        # Prepare all lines in memory before writing
        lines = [f"{read_id}\n" for read_id in sorted(read_ids)]
        
        # Write all lines at once
        f.writelines(lines)

def write_adapter_info(read_info, barcode_umi_data, output_file, delimiter='\t', buffer_size=8192):
    """Write adapter information to a TSV file."""
    with open_file(output_file, 'w', buffer_size) as f:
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
            "adapter2_rev_comp",
            "cell_barcode",
            "umi",
            "has_polyT"
        ]
        f.write(delimiter.join(header) + '\n')
        
        # Prepare all lines in memory before writing
        lines = []
        for read_id, info in sorted(read_info.items()):
            adapter1 = info['adapter1'] or {'errors': '', 'start_pos': '', 'end_pos': '', 'rev_comp': ''}
            adapter2 = info['adapter2'] or {'errors': '', 'start_pos': '', 'end_pos': '', 'rev_comp': ''}
            
            # Get barcode, UMI, and polyT flag if available
            cell_barcode = ""
            umi = ""
            has_polyT = "0"
            if read_id in barcode_umi_data:
                cell_barcode = barcode_umi_data[read_id]['cell_barcode']
                umi = barcode_umi_data[read_id]['umi']
                has_polyT = str(barcode_umi_data[read_id]['has_polyT'])
                
            row = [
                read_id,
                adapter1['errors'],
                adapter1['start_pos'],
                adapter1['end_pos'],
                adapter1['rev_comp'],
                adapter2['errors'],
                adapter2['start_pos'],
                adapter2['end_pos'],
                adapter2['rev_comp'],
                cell_barcode,
                umi,
                has_polyT
            ]
            lines.append(delimiter.join(row) + '\n')
        
        # Write all lines at once
        f.writelines(lines)

def write_fastq_sequences(read_data, output_file, filter_type=None, read_ids=None, buffer_size=8192):
    """Write sequences in FASTQ format."""
    with open_file(output_file, 'w', buffer_size) as f:
        # If read_ids is provided as a list, convert to a set for O(1) lookups
        read_id_set = set(read_ids) if read_ids else None
        
        # Prepare all lines in memory before writing
        lines = []
        for read_id, data in sorted(read_data.items()):
            # Skip if we're filtering by read IDs and this one isn't in the set
            if read_id_set is not None and read_id not in read_id_set:
                continue
                
            sequence = data['sequence']
            quality = data['quality']
            
            # Use original read ID without adding barcode/UMI
            header = f"@{read_id}"
                
            # Check if quality string is empty or too short
            if not quality or len(quality) < len(sequence):
                # Generate a default quality string (all 'I' chars which is high quality)
                quality = "I" * len(sequence)
                
            # Append FASTQ entry
            lines.append(f"{header}\n{sequence}\n+\n{quality}\n")
        
        # Write all lines at once
        f.writelines(lines)

def main():
    args = parse_args()
    
    print(f"\nRunning optimized script to process cutadapt output")
    print(f"==================================================")
    print(f"Processing {args.platform.upper()} data with {args.threads} threads")
    print(f"Chunk size: {args.chunk_size}, Buffer size: {args.buffer_size}")
    
    # Process cutadapt linked output in parallel
    read_data, full_length_data, barcode_umi_data, single_primer_reads, no_primer_reads = process_cutadapt_file_parallel(
        args.input,
        platform=args.platform,
        chunk_size=args.chunk_size, 
        threads=args.threads, 
        buffer_size=args.buffer_size
    )
    
    # Get list of full-length read IDs (reads with both adapters)
    full_length_reads = []
    for read_id, info in read_data.items():
        if info['adapter1'] and info['adapter2'] and read_id in full_length_data:
            full_length_reads.append(read_id)
    
    # Print summary statistics
    print(f"Total unique reads processed: {len(read_data) + len([r for r in no_primer_reads if r not in read_data])}")
    print(f"Reads with adapter info: {len(read_data)}")
    print(f"Reads with sequence data: {len(full_length_data)}")
    print(f"Full-length reads identified: {len(full_length_reads)}")
    print(f"Single primer reads identified: {len(single_primer_reads)}")
    print(f"No primer reads identified: {len(no_primer_reads)}")
    print(f"Reads with barcode/UMI data: {len(barcode_umi_data)}")
    
    # Write read IDs with barcode and UMI to output file
    write_read_ids_with_barcode_umi(full_length_reads, barcode_umi_data, args.output, args.buffer_size)
    print(f"Full-length read IDs with barcode/UMI written to: {args.output}")
    
    # Write adapter information if requested
    if args.info_tsv:
        write_adapter_info(read_data, barcode_umi_data, args.info_tsv, args.tsv_delimiter, args.buffer_size)
        print(f"Adapter information written to: {args.info_tsv}")
    
    # Write sequences in FASTQ format if requested
    if args.out_fastq:
        if args.separate_fastq:
            # Get base filename and extension for output FASTQ
            base_name, extension = os.path.splitext(args.out_fastq)
            
            # Write full-length reads
            full_length_fastq = f"{base_name}_full_length{extension}"
            write_fastq_sequences(full_length_data, full_length_fastq, read_ids=full_length_reads, buffer_size=args.buffer_size)
            print(f"Full-length sequences written to FASTQ: {full_length_fastq}")
            
            # Write single-primer reads
            single_primer_fastq = f"{base_name}_single_primer{extension}"
            write_fastq_sequences(full_length_data, single_primer_fastq, read_ids=single_primer_reads, buffer_size=args.buffer_size)
            print(f"Single-primer sequences written to FASTQ: {single_primer_fastq}")
            
            # Write no-primer reads
            no_primer_fastq = f"{base_name}_no_primer{extension}"
            write_fastq_sequences(full_length_data, no_primer_fastq, read_ids=no_primer_reads, buffer_size=args.buffer_size)
            print(f"No-primer sequences written to FASTQ: {no_primer_fastq}")
        
        # Write all sequences combined if requested output file is provided
        write_fastq_sequences(full_length_data, args.out_fastq, buffer_size=args.buffer_size)
        print(f"All sequences written to FASTQ: {args.out_fastq}")
    
    # Write single primer reads if requested
    if args.single_primer_output:
        write_read_ids(single_primer_reads, args.single_primer_output, args.buffer_size)
        print(f"Single primer read IDs written to: {args.single_primer_output}")
    
    # Write no primer reads if requested
    if args.no_primer_output:
        write_read_ids(no_primer_reads, args.no_primer_output, args.buffer_size)
        print(f"No primer read IDs written to: {args.no_primer_output}")

if __name__ == "__main__":
    main()