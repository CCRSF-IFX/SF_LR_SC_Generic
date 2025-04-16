#!/usr/bin/env python3
"""
Extract reads from cutadapt_linked.txt output with modified criteria.

This script processes cutadapt linked adapter information and extracts reads
based on adapter matches. It outputs adapter information and read sequences without
attaching barcode/UMI to read names, and also outputs reads with only one primer or no primer.

Usage:
    python fixed_script.py --input cutadapt_linked.txt --output processed_reads.txt [--info_tsv adapter_info.tsv] [--out_fastq processed_reads.fastq] [--single_primer_output single_primer_reads.txt] [--no_primer_output no_primer_reads.txt]
"""

import argparse
import os
import sys
from collections import defaultdict

def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description='Process ONT reads from cutadapt linked output with modified criteria.')
    parser.add_argument('--input', required=True, help='Input cutadapt_linked.txt file')
    parser.add_argument('--output', required=True, help='Output file with list of full-length read IDs and barcode/UMI info')
    parser.add_argument('--info_tsv', help='Output TSV file with detailed adapter information')
    parser.add_argument('--out_fastq', help='Output FASTQ file with reads (barcode/UMI NOT added to read IDs)')
    parser.add_argument('--single_primer_output', help='Output file with read IDs that have only one primer')
    parser.add_argument('--no_primer_output', help='Output file with read IDs that have no primers')
    parser.add_argument('--tsv_delimiter', default='\t', help='Delimiter for the info TSV file (default: tab)')
    parser.add_argument('--separate_fastq', action='store_true', help='Output separate FASTQ files for full-length, single-primer, and no-primer reads')
    
    return parser.parse_args()

def process_cutadapt_file(input_file):

    print(f"Reading cutadapt file: {input_file}")
    
    # Check if file exists and is readable
    if not os.path.isfile(input_file):
        print(f"ERROR: Input file '{input_file}' does not exist!")
        sys.exit(1)
        
    # Check file size to make sure it's not empty
    file_size = os.path.getsize(input_file)
    if file_size == 0:
        print(f"WARNING: Input file '{input_file}' is empty!")
        return {}, {}, {}, [], []
    
    # Process cutadapt linked output
    read_data = {}
    full_length_data = {}  # Will contain both sequence and quality scores
    barcode_umi_data = {}
    single_primer_reads = []
    no_primer_reads = []
    processed_reads = set()  # Set to track which reads we've processed
    no_match_reads = set()  # Set to track reads with "-1" error value
    
    # First pass: collect adapter 1 information and sequences
    adapter1_sequences = {}
    line_count = 0
    with open(input_file, 'r') as f:
        for line in f:
            line_count += 1
            line = line.strip()
            if not line:
                continue
                
            fields = line.split('\t')
            
            # Skip lines that don't have enough fields
            if len(fields) < 10:
                continue
                
            # Extract read name
            read_id = fields[0]
            processed_reads.add(read_id)  # Mark this read as processed
            
            # Initialize read data if needed
            if read_id not in read_data:
                read_data[read_id] = {'adapter1': None, 'adapter2': None}
                
            # Check if this is an adapter line or a no-primer line
            if fields[3] == '-1':
                # This is a read with no primer match - we still want to store its sequence if available
                if len(fields) > 6 and fields[6]:  # Sequence before where adapter would be
                    sequence = fields[6]
                    
                    # Extract quality scores if available
                    quality = ""
                    if len(fields) > 10 and fields[10]:
                        quality = fields[10]
                    elif len(fields) > 11 and fields[11]:
                        quality = fields[11]
                        
                    full_length_data[read_id] = {
                        'sequence': sequence,
                        'quality': quality
                    }
                
                # Add to the set of no-match reads
                no_match_reads.add(read_id)
            else:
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
                    
                    # Save adapter info
                    if adapter_type == '1':
                        read_data[read_id]['adapter1'] = adapter_info
                        
                        # Save the sequence after adapter 1 - this contains the barcode and UMI
                        if len(fields) > 8 and fields[8]:  # Column 8 is the sequence after adapter
                            adapter1_sequences[read_id] = fields[8]
                            
                    elif adapter_type == '2':
                        read_data[read_id]['adapter2'] = adapter_info
                        
                        # For adapter 2 (1;2), extract the full-length sequence and quality from columns 6 and 10-12
                        if fields[6]:  # Sequence before the adapter
                            sequence = fields[6]
                            
                            # Extract quality scores if available (should be in column 10 or 11)
                            quality = ""
                            if len(fields) > 10 and fields[10]:
                                quality = fields[10]
                            elif len(fields) > 11 and fields[11]:
                                quality = fields[11]
                                
                            full_length_data[read_id] = {
                                'sequence': sequence,
                                'quality': quality
                            }
    
    # Extract cell barcode and UMI from sequences after adapter 1, and check for polyT
    for read_id, sequence in adapter1_sequences.items():
        cell_barcode = ""
        umi = ""
        has_polyT = 0
        
        if len(sequence) >= 28:  # Need at least 16bp + 12bp
            cell_barcode = sequence[:16]
            umi = sequence[16:28]
            
            # Check for polyT (at least 10 T's in a stretch of 15 bases after barcode+UMI)
            if len(sequence) > 28:
                # Look at the next 15 bases after barcode+UMI
                polyT_region = sequence[28:min(43, len(sequence))]
                t_count = polyT_region.count('T')
                if t_count >= 10:  # Consider it polyT if at least 10 T's in 15 bases
                    has_polyT = 1
        else:
            # Handle case where sequence is too short
            cell_barcode = sequence[:min(16, len(sequence))]
            umi = sequence[16:min(28, len(sequence))] if len(sequence) > 16 else ""
        
        barcode_umi_data[read_id] = {
            'cell_barcode': cell_barcode,
            'umi': umi,
            'has_polyT': has_polyT
        }
    
    # Identify reads with only one primer
    for read_id, info in read_data.items():
        if info['adapter1'] and not info['adapter2']:
            single_primer_reads.append(read_id)
        elif not info['adapter1'] and info['adapter2']:
            single_primer_reads.append(read_id)
    
    # Transfer reads from the no_match_reads set to no_primer_reads list
    for read_id in no_match_reads:
        if read_id not in no_primer_reads:
            no_primer_reads.append(read_id)
            
    # Also identify no-primer reads as those with no adapter matches in read_data
    for read_id, info in read_data.items():
        if not info['adapter1'] and not info['adapter2'] and read_id not in no_primer_reads:
            no_primer_reads.append(read_id)
            
    # Add some debug output
    print(f"Debug: Found {len(no_match_reads)} reads with '-1' error value")
    
    return read_data, full_length_data, barcode_umi_data, single_primer_reads, no_primer_reads

def write_read_ids_with_barcode_umi(read_ids, barcode_umi_data, output_file):

    with open(output_file, 'w') as f:
        # Write header
        f.write("read_id\tcell_barcode\tumi\thas_polyT\n")
        
        # Write data for each read
        for read_id in sorted(read_ids):
            if read_id in barcode_umi_data:
                cell_barcode = barcode_umi_data[read_id]['cell_barcode']
                umi = barcode_umi_data[read_id]['umi']
                has_polyT = str(barcode_umi_data[read_id]['has_polyT'])
            else:
                cell_barcode = ""
                umi = ""
                has_polyT = "0"
                
            f.write(f"{read_id}\t{cell_barcode}\t{umi}\t{has_polyT}\n")

def write_read_ids(read_ids, output_file):

    with open(output_file, 'w') as f:
        # Write header
        f.write("read_id\n")
        
        # Write data for each read
        for read_id in sorted(read_ids):
            f.write(f"{read_id}\n")

def write_adapter_info(read_info, barcode_umi_data, output_file, delimiter='\t'):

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
            "adapter2_rev_comp",
            "cell_barcode",
            "umi",
            "has_polyT"
        ]
        f.write(delimiter.join(header) + '\n')
        
        # Write data for each read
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
            f.write(delimiter.join(row) + '\n')

def write_fastq_sequences(read_data, output_file, filter_type=None, read_ids=None):

    with open(output_file, 'w') as f:
        for read_id, data in sorted(read_data.items()):
            # Skip if we're filtering by read IDs and this one isn't in the list
            if read_ids is not None and read_id not in read_ids:
                continue
                
            sequence = data['sequence']
            quality = data['quality']
            
            # Use original read ID without adding barcode/UMI
            header = f"@{read_id}"
                
            # Check if quality string is empty or too short
            if not quality or len(quality) < len(sequence):
                # Generate a default quality string (all 'I' chars which is high quality)
                quality = "I" * len(sequence)
                
            # Write FASTQ entry
            f.write(f"{header}\n{sequence}\n+\n{quality}\n")

def main():

    args = parse_args()
    
    print(f"\nRunning fixed script to process cutadapt output")
    print(f"================================================")
    
    # Process cutadapt linked output
    read_data, full_length_data, barcode_umi_data, single_primer_reads, no_primer_reads = process_cutadapt_file(args.input)
    
    # Get list of full-length read IDs (reads with both adapters)
    full_length_reads = []
    for read_id, info in read_data.items():
        if info['adapter1'] and info['adapter2'] and read_id in full_length_data:
            full_length_reads.append(read_id)
    
    # Print summary statistics
    print(f"Total unique reads processed: {len(read_data) + len(no_primer_reads)}")
    print(f"Reads with adapter info: {len(read_data)}")
    print(f"Reads with sequence data: {len(full_length_data)}")
    print(f"Full-length reads identified: {len(full_length_reads)}")
    print(f"Single primer reads identified: {len(single_primer_reads)}")
    print(f"No primer reads identified: {len(no_primer_reads)}")
    print(f"Reads with barcode/UMI data: {len(barcode_umi_data)}")
    
    # Write read IDs with barcode and UMI to output file
    write_read_ids_with_barcode_umi(full_length_reads, barcode_umi_data, args.output)
    print(f"Full-length read IDs with barcode/UMI written to: {args.output}")
    
    # Write adapter information if requested
    if args.info_tsv:
        write_adapter_info(read_data, barcode_umi_data, args.info_tsv, args.tsv_delimiter)
        print(f"Adapter information written to: {args.info_tsv}")
    
    # Write sequences in FASTQ format if requested
    if args.out_fastq:
        if args.separate_fastq:
            # Get base filename and extension for output FASTQ
            base_name, extension = os.path.splitext(args.out_fastq)
            
            # Write full-length reads
            full_length_fastq = f"{base_name}_full_length{extension}"
            write_fastq_sequences(full_length_data, full_length_fastq, read_ids=full_length_reads)
            print(f"Full-length sequences written to FASTQ: {full_length_fastq}")
            
            # Write single-primer reads
            single_primer_fastq = f"{base_name}_single_primer{extension}"
            write_fastq_sequences(full_length_data, single_primer_fastq, read_ids=single_primer_reads)
            print(f"Single-primer sequences written to FASTQ: {single_primer_fastq}")
            
            # Write no-primer reads
            no_primer_fastq = f"{base_name}_no_primer{extension}"
            write_fastq_sequences(full_length_data, no_primer_fastq, read_ids=no_primer_reads)
            print(f"No-primer sequences written to FASTQ: {no_primer_fastq}")
        
        # Write all sequences combined if requested output file is provided
        write_fastq_sequences(full_length_data, args.out_fastq)
        print(f"All sequences written to FASTQ: {args.out_fastq}")
    
    # Write single primer reads if requested
    if args.single_primer_output:
        write_read_ids(single_primer_reads, args.single_primer_output)
        print(f"Single primer read IDs written to: {args.single_primer_output}")
    
    # Write no primer reads if requested
    if args.no_primer_output:
        write_read_ids(no_primer_reads, args.no_primer_output)
        print(f"No primer read IDs written to: {args.no_primer_output}")

if __name__ == "__main__":
    main()
