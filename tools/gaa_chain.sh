#!/bin/bash
# Runs the 16 input files of the full GAA flow in order (cases/gaa).
# Each file restarts from the last state of the preceding one, so all
# of them write to the same output directory.
# Usage:  bash tools/gaa_chain.sh [output directory]      (default: results/gaa)
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="${1:-$HERE/../results/gaa}"
for d in A0 B0 C0 E0 G0 J0 K0 L0 M0 N0 P0 Q0 R0 S0 T0 U0; do
  echo "=== trGAA-$d ==="
  bash "$HERE/run.sh" "$HERE/../cases/gaa/trGAA-$d.txt" "$OUT" || { echo "FAILED at $d"; exit 1; }
done
echo "=== chain done ==="
