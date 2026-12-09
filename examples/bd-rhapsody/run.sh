#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  printf 'Usage: %s BD_SAMPLE_DIR GENES.gtf OUTPUT.h5ad\n' "$0" >&2
  exit 64
fi

# `runbd` discovers the [sample]_Bioproduct.bam and, when present, the
# putative-cell barcodes in [sample]_RSEC_MolsPerCell_MEX.zip, and applies the
# BD Rhapsody conventions (integer CB labels, MA molecular identifiers, CN
# putative cells). Add `--min-molecules 0` to keep every cell and
# `--no-sample-prefix` to preserve the native cell-label index as the CellID.
scindere runbd "$1" --gtf "$2" --output "$3"