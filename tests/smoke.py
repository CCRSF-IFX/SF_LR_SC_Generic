#!/usr/bin/env python3
"""Exercise the release workflow with generated non-biological test fixtures."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile

from scipy.io import mmread


REPO = Path(__file__).resolve().parents[1]
MATRIX_RULES = [
    "generate_transcript_matrix", "filter_transcript_matrix", "transcript_matrix_to_mtx",
    "generate_gene_matrix", "filter_gene_matrix", "gene_matrix_to_mtx",
]


def run(*args):
    subprocess.run([str(REPO / "workflow" / "submit.sh"), *args], check=True, env=os.environ)


def main():
    with tempfile.TemporaryDirectory(prefix="lr sc smoke ") as work:
        root = Path(work)
        inputs = root / "test inputs"
        inputs.mkdir()
        kit = {"test": {"read_structure": [
            {"component": "adapter1", "sequence": "ACCTTAGG"},
            {"component": "adapter2", "sequence": "GGTTCAAC"},
            {"component": "cell_barcode", "length": 4},
            {"component": "umi", "length": 4},
        ]}}
        (inputs / "kit.yaml").write_text(json.dumps(kit))
        with gzip.open(inputs / "reads.fastq.gz", "wt") as handle:
            handle.write("@test-read\nACCTTAGGAAAAGGTTCAAC\n+\nIIIIIIIIIIIIIIIIIIII\n")
        (inputs / "ref.fa").write_text(">test-contig\nACCTTAGGAAAAGGTTCAAC\n")
        (inputs / "ref.gtf").write_text(
            'test-contig\ttest\texon\t1\t20\t.\t+\t.\tgene_id "feature-A"; transcript_id "feature-A";\n'
        )
        config = {
            "samples": {"test": "test inputs/reads.fastq.gz"},
            "sequencer": "ont", "ref_genome": "test inputs/ref.fa",
            "ref_gtf": "test inputs/ref.gtf", "single_cell_kit": "test",
            "kit_config": "test inputs/kit.yaml",
            "min_expressing_cells": 1, "min_transcript_counts": 1, "min_gene_counts": 1,
        }
        cfg = root / "config.yaml"
        cfg.write_text(json.dumps(config))
        common = ["--directory", work, "--configfile", str(cfg), "--cores", "2"]
        # Build the complete DAG but do not call third-party bioinformatics programs.
        run(*common, "--dry-run")
        # Invalid input must be rejected rather than producing an empty DAG.
        cfg.write_text(json.dumps(dict(config, samples={})))
        try:
            run(*common, "--dry-run")
        except subprocess.CalledProcessError:
            pass
        else:
            raise AssertionError("empty sample set unexpectedly passed")
        cfg.write_text(json.dumps(config))
        sample = root / "Sample_test"
        sample.mkdir()
        # Duplicate molecule crosses chunk boundaries. Two features and three cells
        # intentionally produce a non-square matrix, detecting transposed output.
        rows = (
            "readA_AAAA_TTTT\tAssigned\t1\tfeature-A\n"
            "readB_CCCC_ACGT\tAssigned\t1\tfeature-B\n"
            "readC_AAAA_TTTT\tAssigned\t1\tfeature-A\n"
            "readD_GGGG_AAAA\tAssigned\t1\tfeature-A\n"
        )
        for level in ("transcript", "gene"):
            (sample / f"deduped.{level}.bam.featureCounts").write_text(rows)
        # Execute real matrix rules on synthetic assignments, without substituting
        # fake tools for the alignment/annotation stages.
        run(
            "Sample_test/transcript_matrix/matrix.mtx", "Sample_test/gene_matrix/matrix.mtx",
            *common, "--allowed-rules", *MATRIX_RULES,
        )
        for level in ("transcript", "gene"):
            directory = sample / f"{level}_matrix"
            matrix = mmread(str(directory / "matrix.mtx")).toarray()
            with (directory / "features.tsv").open() as handle:
                features = [row[1] for row in csv.reader(handle, delimiter="\t")]
            barcodes = (directory / "barcodes.tsv").read_text().splitlines()
            assert matrix.shape == (2, 3), matrix.shape
            assert int(matrix.sum()) == 3, matrix.tolist()
            assert matrix[features.index("feature-A"), barcodes.index("AAAA-1")] == 1
            assert matrix[features.index("feature-B"), barcodes.index("CCCC-1")] == 1
    print("Portable DAG and synthetic gene/transcript matrix smoke test passed.")


if __name__ == "__main__":
    main()
