#!/usr/bin/env bash
# Run Snakemake with an optional site-managed profile; no built-in cluster paths.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
exec snakemake --snakefile "$here/Snakefile" "$@"
