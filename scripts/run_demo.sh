#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -ne 1 ]]; then
    printf 'Usage: %s NEW_OUTPUT_DIRECTORY\n' "$0" >&2
    exit 2
fi
exec "$ROOT/scripts/genomic-data-validator" --root "$ROOT/examples/demo/data" \
    --samples "$ROOT/examples/demo/samples.tsv" --expected "$ROOT/examples/demo/expected.tsv" --out "$1"
