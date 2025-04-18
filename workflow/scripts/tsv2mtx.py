#!/usr/bin/env python3
"""
Convert a TSV matrix to Matrix Market format with standard features.tsv and barcodes.tsv files.
Usage: python tsv2mtx.py input_matrix.tsv output_prefix
"""

import sys
import pandas as pd
import scipy.io
import numpy as np
import os

def convert_tsv_to_mtx(tsv_file, output_prefix):
    """
    Convert TSV matrix to standard Matrix Market format with features.tsv and barcodes.tsv files
    
    Args:
        tsv_file: Path to input TSV file with genes as rows and cells as columns
        output_prefix: Prefix for output files (will create prefix.mtx, prefix.features.tsv, prefix.barcodes.tsv)
    """
    # Load the matrix
    print(f"Loading matrix from {tsv_file}...")
    mat = pd.read_csv(tsv_file, sep='\t', index_col=0)
    
    # Get feature and barcode lists
    features = mat.index.tolist()
    barcodes = mat.columns.tolist()
    
    # Ensure output directory exists
    os.makedirs(os.path.dirname(output_prefix) if os.path.dirname(output_prefix) else '.', exist_ok=True)
    
    # Create standard output filenames
    mtx_file = f"{output_prefix}.mtx"
    features_file = f"{output_prefix}.features.tsv"
    barcodes_file = f"{output_prefix}.barcodes.tsv"
    
    # Convert matrix to COO format for coordinate output
    sparse_matrix = scipy.sparse.coo_matrix(mat.values)
    
    # Write Matrix Market file manually in coordinate format with header
    print(f"Writing Matrix Market file to {mtx_file}...")
    with open(mtx_file, 'w') as f:
        # Write header
        f.write("%%MatrixMarket matrix coordinate integer general\n")
        f.write('%metadata_json: {"software_version": "single-cell","format_version": 2}\n')
        
        # Write dimensions: features (rows), barcodes (cols), non-zero entries
        f.write(f"{sparse_matrix.shape[0]} {sparse_matrix.shape[1]} {sparse_matrix.nnz}\n")
        
        # Write data in coordinate format (1-indexed)
        for i, j, v in zip(sparse_matrix.row, sparse_matrix.col, sparse_matrix.data):
            f.write(f"{i+1} {j+1} {int(v)}\n")
    
    # Write features file
    print(f"Writing features file to {features_file}...")
    with open(features_file, 'w') as f:
        for idx, feature in enumerate(features):
            # Format: unknown_XXXXX   FEATUREID   Gene Expression
            feature_id = f"unknown_{idx:05d}"
            f.write(f"{feature_id}\t{feature}\tGene Expression\n")
    
    # Write barcodes file
    print(f"Writing barcodes file to {barcodes_file}...")
    with open(barcodes_file, 'w') as f:
        for barcode in barcodes:
            # Add -1 suffix if not already present
            if not barcode.endswith('-1'):
                barcode = f"{barcode}-1"
            f.write(f"{barcode}\n")
    
    print(f"Conversion complete!")
    print(f"Matrix dimensions: {sparse_matrix.shape[0]} features × {sparse_matrix.shape[1]} cells")
    print(f"Non-zero entries: {sparse_matrix.nnz}")
    print(f"Created: {mtx_file}, {features_file}, {barcodes_file}")

def main():
    if len(sys.argv) != 3:
        print("Usage: python tsv2mtx.py input_matrix.tsv output_prefix")
        print("  Example: python tsv2mtx.py filtered_matrix.tsv ./results/matrix")
        print("  Will create matrix.mtx, matrix.features.tsv, and matrix.barcodes.tsv")
        sys.exit(1)
    
    tsv_file = sys.argv[1]
    output_prefix = sys.argv[2]
    convert_tsv_to_mtx(tsv_file, output_prefix)

if __name__ == "__main__":
    main()