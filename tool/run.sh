#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
if [ "$#" -ne 3 ]; then
  echo "usage: run.sh alignment.fasta output.nwk threads" >&2
  exit 2
fi
export OMP_NUM_THREADS="$3"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
exec "$base/treebuild" "$1" "$2" "$3"
