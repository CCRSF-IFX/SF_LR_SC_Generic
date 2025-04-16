#!/usr/bin/env python
"""
Convert transcript-level matrix to gene-level matrix using transcript-to-gene mapping
Usage: python tx2gene_matrix.py transcript_matrix.tsv tx2gene.tsv output_prefix min_cells min_counts
"""

import sys
import pandas as pd
import numpy as np
import scipy.io

def create_gene_matrix(transcript_matrix_file, tx2gene_file, output_prefix, min_cells=3, min_counts=10):

    # Load transcript-to-gene mapping
    tx2gene = pd.read_csv(tx2gene_file, sep='\t')
    tx2gene_dict = dict(zip(tx2gene['transcript_id'], tx2gene['gene_id']))
    
    # Load transcript matrix
    tx_matrix = pd.read_csv(transcript_matrix_file, sep='\t', index_col=0)
    
    # Create gene matrix by summing transcript counts
    print(f"Creating gene matrix from {tx_matrix.shape[0]} transcripts across {tx_matrix.shape[1]} cells")
    gene_matrix = pd.DataFrame(index=list(set(tx2gene_dict.values())), columns=tx_matrix.columns)
    gene_matrix = gene_matrix.fillna(0)
    
    # Map transcripts to genes and sum counts
    mapped_transcripts = 0
    for tx_id in tx_matrix.index:
        if tx_id in tx2gene_dict:
            gene_id = tx2gene_dict[tx_id]
            gene_matrix.loc[gene_id] += tx_matrix.loc[tx_id]
            mapped_transcripts += 1
    
    print(f"Successfully mapped {mapped_transcripts} of {tx_matrix.shape[0]} transcripts to genes")
    
    # Remove genes with all zeros
    gene_matrix = gene_matrix.loc[~(gene_matrix==0).all(axis=1)]
    print(f"Gene matrix has {gene_matrix.shape[0]} genes with non-zero counts")
    
    # Save the gene matrix
    gene_matrix_file = f"{output_prefix}_matrix.tsv"
    gene_matrix.to_csv(gene_matrix_file, sep='\t')
    print(f"Saved gene matrix to {gene_matrix_file}")
    
    # Filter the gene matrix
    gene_cells = (gene_matrix > 0).sum(axis=1)
    gene_counts = gene_matrix.sum(axis=1)
    filtered_genes = gene_matrix.index[
        (gene_cells >= min_cells) & 
        (gene_counts >= min_counts)
    ]
    filtered_matrix = gene_matrix.loc[filtered_genes]
    
    print(f"Filtered matrix has {filtered_matrix.shape[0]} genes expressed in at least {min_cells} cells with at least {min_counts} counts")
    
    # Save filtered matrix
    filtered_matrix_file = f"{output_prefix}_filtered_matrix.tsv"
    filtered_matrix.to_csv(filtered_matrix_file, sep='\t')
    print(f"Saved filtered gene matrix to {filtered_matrix_file}")
    
    # Convert to matrix market format
    cells = filtered_matrix.columns.tolist()
    genes = filtered_matrix.index.tolist()
    mtx = scipy.sparse.csr_matrix(filtered_matrix.values)
    
    mtx_file = f"{output_prefix}_matrix.mtx"
    scipy.io.mmwrite(mtx_file, mtx)
    
    genes_file = mtx_file.replace('.mtx', '.genes.txt')
    with open(genes_file, 'w') as f:
        f.write('\n'.join(genes))
    
    barcodes_file = mtx_file.replace('.mtx', '.barcodes.txt')
    with open(barcodes_file, 'w') as f:
        f.write('\n'.join(cells))
    
    print(f"Created Matrix Market files: {mtx_file}, {genes_file}, {barcodes_file}")

if __name__ == "__main__":
    if len(sys.argv) != 6:
        print("Usage: python tx2gene_matrix.py transcript_matrix.tsv tx2gene.tsv output_prefix min_cells min_counts")
        sys.exit(1)
    
    transcript_matrix_file = sys.argv[1]
    tx2gene_file = sys.argv[2]
    output_prefix = sys.argv[3]
    min_cells = int(sys.argv[4])
    min_counts = int(sys.argv[5])
    
    create_gene_matrix(transcript_matrix_file, tx2gene_file, output_prefix, min_cells, min_counts)