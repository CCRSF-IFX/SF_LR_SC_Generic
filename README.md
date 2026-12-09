# Long-read single-cell RNA workflow

Snakemake workflow for demultiplexed, basecalled long-read single-cell RNA
FASTQs from Oxford Nanopore and PacBio. It identifies linked adapters, calls
and extracts cell barcodes and UMIs, aligns reads with FLAIR, deduplicates reads,
builds and compares transcript models (StringTie and gffcompare), and uses
featureCounts assignments to generate per-cell transcript and gene count
matrices. This is not a basecaller or a sample demultiplexer.

## Setup

Use an isolated Linux environment. The included Conda environment lists the
dependencies for a full run; the release smoke test below can be run with only
Snakemake, pandas, PyYAML and SciPy. A full solve and platform-specific run are
still required before treating a release candidate as validated.

```bash
conda env create -f environment.yml
conda activate sf-lr-sc-generic
```

Inputs:

1. One basecalled FASTQ (.fastq or .fastq.gz) per sample. If a sample spans
   sequencing runs, combine only the confirmed same-sample reads upstream.
2. A genomic reference FASTA and matching GTF annotation.
3. A kit YAML for the actual library read structure. It has one top-level key
   per kit; each key has a `read_structure` list with entries for `adapter1`
   and `adapter2` (each with a `sequence`), and `cell_barcode` and `umi`
   (each with an integer `length`). The `cell_barcode` entry may specify
   `reference_file` with the user-supplied barcode whitelist. Do not use the
   synthetic test's adapter settings for real libraries.

Copy `config/config.yaml` into a separate work directory and edit its paths,
sample mapping, kit name, sequencer (`ont` or `pacbio`) and thresholds. Paths in
the YAML files are interpreted relative to the workflow working directory unless
absolute. The workflow does not fetch or distribute genome, adapter, or whitelist
assets; supply the appropriate, approved inputs. Put the external bioinformatics
commands on PATH; `stringtie_path` and `gffcompare_path` can override their
executable paths. No site-specific module load or environment activation is run
within individual rules.

## Run

From the checkout, with a populated work directory:

```bash
workflow/submit.sh --directory /path/to/work --configfile /path/to/work/config.yaml --cores 4 --dry-run
workflow/submit.sh --directory /path/to/work --configfile /path/to/work/config.yaml --cores 4
```

Use a local Slurm profile if running on a cluster (pass `--profile` and its
path). Review resource requests and map partition labels and limits to your
site. Rule resource hints reflect large datasets and do not provision hardware
in local execution. Do not run large workloads on a login node.

Within each `Sample_<id>/`, the workflow produces raw and filtered TSV count
matrices and Matrix Market bundles (`matrix.mtx`, `features.tsv`, and
`barcodes.tsv`) for transcript and gene levels. Matrix Market rows are features
and columns are cells. Outputs also include saturation plots, a MultiQC HTML
report, and sample read-flow summaries. An optional transcript-to-gene
aggregation rule is available as a separate target; the default gene matrix uses
gene assignments directly. Multiprocessing deduplicates each (cell, feature,
UMI) across chunks before counting; very large inputs can require substantial
memory during this merge.

## Smoke test

```bash
python tests/smoke.py
```

This generates all fixtures locally, checks the full dry-run graph, and runs the
six real count, filter, and Matrix Market rules on synthetic featureCounts
assignments. It checks non-square matrix orientation and a duplicate UMI that
falls in different worker chunks. It does not exercise third-party tools,
confirm the library read structure for any real kit, or validate end-to-end
quantification. For a full release, supply an approved test library for each
claimed platform and compare counts, barcode retention and report outputs
against a reviewed baseline. Compare peak memory (RSS) as well: merging UMIs
across chunks retains UMI identifiers until counting, so legacy execution
memory estimates do not establish release-scale performance.

See [LICENSE](LICENSE) for the existing license and attribution.
