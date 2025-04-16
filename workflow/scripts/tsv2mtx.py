#!/usr/bin/env python
"""
Convert a TSV matrix to Matrix Market format with gene and barcode files.
Usage: python tsv2mtx.py input_matrix.tsv output_matrix.mtx
"""

import sys
import pandas as pd
import scipy.io
import numpy as np

def convert_tsv_to_mtx(tsv_file, mtx_file):
    # Load the matrix
    mat = pd.read_csv(tsv_file, sep='\t', index_col=0)
    
    # Get feature and barcode lists
    features = mat.index.tolist()
    barcodes = mat.columns.tolist()
    
    # Convert to sparse matrix and write to MTX
    sparse_matrix = scipy.sparse.csr_matrix(mat.values)
    scipy.io.mmwrite(mtx_file, sparse_matrix)
    
    # Write features (genes/transcripts) file
    genes_file = mtx_file.replace('.mtx', '.genes.txt')
    with open(genes_file, 'w') as f:
        f.write('\n'.join(features))
    
    # Write barcodes file
    barcodes_file = mtx_file.replace('.mtx', '.barcodes.txt')
    with open(barcodes_file, 'w') as f:
        f.write('\n'.join(barcodes))
    
    print(f"Created: {mtx_file}, {genes_file}, {barcodes_file}")
    print(f"Matrix dimensions: {sparse_matrix.shape[0]} features × {sparse_matrix.shape[1]} cells")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python tsv2mtx.py input_matrix.tsv output_matrix.mtx")
        sys.exit(1)
    
    tsv_file = sys.argv[1]
    mtx_file = sys.argv[2]
    convert_tsv_to_mtx(tsv_file, mtx_file)