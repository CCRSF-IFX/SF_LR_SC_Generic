#!/usr/bin/env python
"""
Extract transcript_id to gene_id mapping from GTF file
Usage: python create_tx2gene.py input.gtf output.tsv
"""

import sys
import re

def create_tx2gene_mapping(gtf_file, output_file):

    # Regular expressions to extract transcript_id and gene_id
    tx_pattern = re.compile(r'transcript_id \"([^\"]+)\"')
    gene_pattern = re.compile(r'gene_id \"([^\"]+)\"')
    
    # Process GTF file
    tx2gene = {}
    with open(gtf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            if 'transcript_id' not in line or 'gene_id' not in line:
                continue
                
            tx_match = tx_pattern.search(line)
            gene_match = gene_pattern.search(line)
            
            if tx_match and gene_match:
                tx_id = tx_match.group(1)
                gene_id = gene_match.group(1)
                tx2gene[tx_id] = gene_id
    
    # Write mapping to file
    with open(output_file, 'w') as out:
        out.write('transcript_id\tgene_id\n')
        for tx_id, gene_id in tx2gene.items():
            out.write(f'{tx_id}\t{gene_id}\n')
    
    print(f"Created transcript-to-gene mapping with {len(tx2gene)} transcripts mapped to {len(set(tx2gene.values()))} genes")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python create_tx2gene.py input.gtf output.tsv")
        sys.exit(1)
    
    gtf_file = sys.argv[1]
    output_file = sys.argv[2]
    create_tx2gene_mapping(gtf_file, output_file)