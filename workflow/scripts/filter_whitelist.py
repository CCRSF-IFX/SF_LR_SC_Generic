#!/usr/bin/env python3
"""
Filter whitelist.txt based on matches to a reference whitelist with at most 1 mismatch allowed.
Optimized for when the input whitelist is much smaller than the reference.

Usage:
    python filter_whitelist.py --input whitelist.txt --reference 3M-3pgex-may-2023.txt --output filtered_whitelist.txt
"""

import argparse
import sys
from collections import defaultdict

def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description='Filter whitelist based on matches to a reference with up to 1 mismatch.')
    parser.add_argument('--input', required=True, help='Input whitelist.txt file')
    parser.add_argument('--reference', required=True, help='Reference whitelist file (3M-3pgex-may-2023.txt)')
    parser.add_argument('--output', required=True, help='Output filtered whitelist file')
    parser.add_argument('--max_mismatches', type=int, default=1, help='Maximum number of mismatches allowed (default: 1)')
    
    return parser.parse_args()

def hamming_distance(s1, s2):
    """Calculate the Hamming distance between two strings of equal length."""
    if len(s1) != len(s2):
        return float('inf')  # Different lengths = infinite distance
    return sum(ch1 != ch2 for ch1, ch2 in zip(s1, s2))

def load_reference_whitelist(reference_file):

    reference_barcodes = set()
    
    with open(reference_file, 'r') as f:
        for line in f:
            barcode = line.strip()
            if barcode:
                reference_barcodes.add(barcode)
    
    return reference_barcodes

def check_barcode_match(barcode, reference_barcodes, max_mismatches=1):

    # First check for exact match (faster)
    if barcode in reference_barcodes:
        return True
        
    # If no exact match and we allow mismatches, check for close matches
    if max_mismatches > 0:
        barcode_len = len(barcode)
        
        # Create a subset of reference barcodes with the same length
        ref_same_len = [ref for ref in reference_barcodes if len(ref) == barcode_len]
        
        # Check against each reference barcode
        for ref in ref_same_len:
            if hamming_distance(barcode, ref) <= max_mismatches:
                return True
    
    return False

def process_whitelist_file(input_file, reference_barcodes, output_file, max_mismatches=1):

    kept_count = 0
    total_count = 0
    
    # Group reference barcodes by length for faster matching
    ref_by_length = defaultdict(list)
    for ref in reference_barcodes:
        ref_by_length[len(ref)].append(ref)
    
    with open(input_file, 'r') as f_in, open(output_file, 'w') as f_out:
        for line in f_in:
            total_count += 1
            parts = line.strip().split('\t')
            
            if not parts:
                continue
                
            barcode = parts[0].strip()
            barcode_len = len(barcode)
            
            # Get reference barcodes of the same length
            matching_refs = ref_by_length.get(barcode_len, [])
            
            # Check for exact match first
            if barcode in reference_barcodes:
                f_out.write(line)
                kept_count += 1
                continue
                
            # If we allow mismatches and have potential matches
            if max_mismatches > 0 and matching_refs:
                for ref in matching_refs:
                    if hamming_distance(barcode, ref) <= max_mismatches:
                        f_out.write(line)
                        kept_count += 1
                        break
    
    return kept_count, total_count

def main():
    args = parse_args()
    
    print(f"Loading reference whitelist from: {args.reference}")
    reference_barcodes = load_reference_whitelist(args.reference)
    print(f"Loaded {len(reference_barcodes)} reference barcodes")
    
    print(f"Processing whitelist: {args.input}")
    kept_count, total_count = process_whitelist_file(
        args.input, 
        reference_barcodes, 
        args.output, 
        args.max_mismatches
    )
    
    print(f"Kept {kept_count} out of {total_count} entries ({kept_count/total_count*100:.2f}% if total_count > 0)")
    print(f"Filtered whitelist written to: {args.output}")

if __name__ == "__main__":
    main()