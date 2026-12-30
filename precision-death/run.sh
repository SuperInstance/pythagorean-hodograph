#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
HARNESS="$HERE/harness"
OUT="$HERE/results"
mkdir -p "$OUT"
cd "$HARNESS"
cargo run --release --offline --bin identity-death -- --out "$OUT"
python3 "$HERE/analyze.py"
