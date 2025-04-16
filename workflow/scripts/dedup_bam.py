#!/usr/bin/env python3
"""
BAM Deduplication Tool

This script deduplicates BAM files by removing duplicate reads that have:
1. The same cell barcode
2. The same UMI (Unique Molecular Identifier)
3. The same mapping location

Usage:
    python dedup_bam.py --input input.bam --output deduped.bam [options]

Author: Claude
Date: March 2025
"""

import argparse
import collections
import logging
import os
import sys
import pysam


def setup_logger():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )
    return logging.getLogger('bam_deduplication')


def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description='Deduplicate BAM files based on barcode, UMI, and position.')
    
    parser.add_argument('--input', '-i', required=True, help='Input BAM file')
    parser.add_argument('--output', '-o', required=True, help='Output BAM file')
    parser.add_argument('--barcode-pattern', default=None, 
                        help='Regex pattern to extract barcode from read name')
    parser.add_argument('--umi-pattern', default=None, 
                        help='Regex pattern to extract UMI from read name')
    parser.add_argument('--barcode-tag', default='CB', 
                        help='BAM tag for cell barcode (default: CB)')
    parser.add_argument('--umi-tag', default='UB', 
                        help='BAM tag for UMI (default: UB)')
    parser.add_argument('--stats', default=None, 
                        help='Output file for deduplication statistics')
    parser.add_argument('--verbose', '-v', action='store_true', 
                        help='Enable verbose output')
    
    return parser.parse_args()


def extract_identifiers(read, args):
    """
    Extract barcode and UMI from a read.
    
    Args:
        read: pysam AlignedSegment
        args: Command line arguments
        
    Returns:
        tuple: (barcode, umi)
    """
    barcode = ""
    umi = ""
    
    # Try to get from tags first
    if read.has_tag(args.barcode_tag):
        barcode = read.get_tag(args.barcode_tag)
    
    if read.has_tag(args.umi_tag):
        umi = read.get_tag(args.umi_tag)
    
    # If not in tags, try to extract from read name
    # This is a simplified approach - adjust based on your actual read ID format
    if not barcode or not umi:
        parts = read.query_name.split('_')
        if len(parts) >= 2:
            # This is just an example - update according to your read ID format
            if not barcode and len(parts) > 1:
                barcode = parts[-2]
            if not umi and len(parts) > 0:
                umi = parts[-1]
    
    return barcode, umi


def dedup_bam(args, logger):
    """
    Deduplicate BAM file based on barcode, UMI, and position.
    
    Args:
        args: Command line arguments
        logger: Logger instance
    """
    try:
        # Open input BAM file
        logger.info(f"Opening input BAM file: {args.input}")
        infile = pysam.AlignmentFile(args.input, "rb")
        
        # Open output BAM file
        logger.info(f"Creating output BAM file: {args.output}")
        outfile = pysam.AlignmentFile(args.output, "wb", template=infile)
        
        # Track statistics
        stats = {
            'total_reads': 0,
            'duplicate_reads': 0,
            'unique_reads': 0,
            'unmapped_reads': 0,
            'reads_without_identifiers': 0
        }
        
        # Track which combinations we've seen
        seen = collections.defaultdict(bool)
        
        # Process reads
        logger.info("Starting deduplication process")
        for read in infile:
            stats['total_reads'] += 1
            
            # Skip unmapped reads
            if read.is_unmapped:
                stats['unmapped_reads'] += 1
                continue
            
            # Extract barcode and UMI
            barcode, umi = extract_identifiers(read, args)
            
            # Skip reads without identifiers
            if not barcode or not umi:
                stats['reads_without_identifiers'] += 1
                continue
            
            # Create a unique key for this read's position + barcode + UMI
            key = (
                read.reference_name,
                read.reference_start,
                read.reference_end,
                read.is_reverse,
                barcode,
                umi
            )
            
            # If we haven't seen this combination before, keep it
            if not seen[key]:
                seen[key] = True
                outfile.write(read)
                stats['unique_reads'] += 1
            else:
                stats['duplicate_reads'] += 1
                
            # Log progress periodically
            if args.verbose and stats['total_reads'] % 1000000 == 0:
                logger.info(f"Processed {stats['total_reads']} reads...")
        
        # Close files
        infile.close()
        outfile.close()
        
        # Write statistics
        logger.info(f"Deduplication complete. Stats:")
        logger.info(f"  Total reads: {stats['total_reads']}")
        logger.info(f"  Unique reads: {stats['unique_reads']}")
        logger.info(f"  Duplicate reads: {stats['duplicate_reads']}")
        logger.info(f"  Unmapped reads: {stats['unmapped_reads']}")
        logger.info(f"  Reads without identifiers: {stats['reads_without_identifiers']}")
        
        if args.stats:
            with open(args.stats, 'w') as stats_file:
                stats_file.write("Metric\tCount\n")
                for key, value in stats.items():
                    stats_file.write(f"{key}\t{value}\n")
        
        # Index the output BAM file
        logger.info(f"Indexing output BAM file: {args.output}")
        pysam.index(args.output)
        
    except Exception as e:
        logger.error(f"Error during deduplication: {str(e)}")
        raise


def main():
    """Main function."""
    # Parse arguments
    args = parse_arguments()
    
    # Set up logger
    logger = setup_logger()
    if args.verbose:
        logger.setLevel(logging.DEBUG)
    
    # Check if input file exists
    if not os.path.exists(args.input):
        logger.error(f"Input file does not exist: {args.input}")
        sys.exit(1)
    
    # Run deduplication
    try:
        logger.info("Starting BAM deduplication")
        dedup_bam(args, logger)
        logger.info("BAM deduplication completed successfully")
    except Exception as e:
        logger.error(f"BAM deduplication failed: {str(e)}")
        sys.exit(1)


if __name__ == "__main__":
    main()

