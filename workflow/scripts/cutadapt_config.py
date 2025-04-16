#!/usr/bin/env python3
"""
Universal ONT single-cell read processor.

This script processes ONT reads from different single-cell kits by adapting to 
their specific structure (adapters, barcode lengths, UMI lengths, etc.)
"""

import argparse
import os
import sys
import yaml
import re
from collections import defaultdict

def parse_args():
    parser = argparse.ArgumentParser(description='Process ONT reads from different single-cell kits')
    parser.add_argument('--input', required=True, help='Input FASTQ/FASTA file with raw reads')
    parser.add_argument('--output', required=True, help='Output prefix for processed files')
    parser.add_argument('--kit', required=True, help='Kit name as defined in config file')
    parser.add_argument('--config', required=True, help='YAML config file with kit definitions')
    parser.add_argument('--cutadapt_path', default='cutadapt', help='Path to cutadapt executable')
    parser.add_argument('--threads', type=int, default=1, help='Number of threads for processing')
    return parser.parse_args()

def load_kit_config(config_file, kit_name):
    """Load kit configuration from YAML file."""
    with open(config_file, 'r') as f:
        configs = yaml.safe_load(f)
    
    if kit_name not in configs:
        raise ValueError(f"Kit '{kit_name}' not found in config file. Available kits: {', '.join(configs.keys())}")
    
    return configs[kit_name]

def generate_cutadapt_command(kit_config, input_file, output_prefix, cutadapt_path, threads):
    """Generate appropriate cutadapt command based on kit configuration."""
    # Find adapter sequences
    adapter1 = None
    adapter2 = None
    
    for component in kit_config['read_structure']:
        if component['component'] == 'adapter1':
            adapter1 = component['sequence']
        elif component['component'] == 'adapter2':
            adapter2 = component['sequence']
    
    if not adapter1 or not adapter2:
        raise ValueError("Adapter sequences not found in kit configuration")
    
    # Generate linked adapter pattern
    linked_adapter = f"{adapter1}...{adapter2}"
    
    # Build cutadapt command
    cmd = [
        cutadapt_path,
        "-a", linked_adapter,
        "--no-trim",
        "-o", "/dev/null",
        input_file,
        "--revcomp",
        "--info-file", f"{output_prefix}_cutadapt_linked.txt",
        "-j", str(threads)
    ]
    
    return cmd

def extract_components(cutadapt_output, kit_config, output_prefix):
    """Extract components (barcode, UMI, etc.) based on kit configuration."""
    # Extract structure information
    structure = kit_config['read_structure']
    
    # Find positions of components
    barcode_info = next((c for c in structure if c['component'] == 'cell_barcode'), None)
    umi_info = next((c for c in structure if c['component'] == 'umi'), None)
    
    if not barcode_info or not umi_info:
        raise ValueError("Barcode or UMI information not found in kit configuration")
    
    barcode_length = barcode_info['length']
    umi_length = umi_info['length']
    
    # Check for polyT/polyA
    poly_component = next((c for c in structure if c['component'] in ['polyT', 'polyA']), None)
    has_poly = bool(poly_component)
    poly_pattern = poly_component['pattern'] if has_poly else None
    poly_direction = poly_component['direction'] if has_poly else None
    
    # Process cutadapt output based on this structure
    # (Implementation details would follow similar approach to your current script)
    # ...

def main():
    args = parse_args()
    
    # Load kit configuration
    kit_config = load_kit_config(args.config, args.kit)
    print(f"Processing reads with kit: {args.kit} - {kit_config['description']}")
    
    # Generate and execute cutadapt command
    cutadapt_cmd = generate_cutadapt_command(
        kit_config, args.input, args.output, args.cutadapt_path, args.threads
    )
    
    # Execute cutadapt (implementation details)
    # ...
    
    # Process cutadapt output according to kit structure
    extract_components(
        f"{args.output}_cutadapt_linked.txt", kit_config, args.output
    )

if __name__ == "__main__":
    main()