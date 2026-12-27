#!/bin/bash
# =====================================================================
#  Run script of Top3D
#    Usage:    bash tools/run.sh <input.txt> [output directory]
#    Example:  bash tools/run.sh cases/gaa/trGAA-A0.txt results/gaa
#    The masks (and the files of [Etch] fluct) are read from the folder
#    of the input file.  The material table and the tolerances are read
#    from config/.
#    Default output directory: results/<name of the folder of the input>
# =====================================================================
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$HERE/.."
if [ -z "$1" ]; then echo "usage: bash tools/run.sh <input.txt> [output_dir]"; exit 1; fi
INP="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
MASKD="$(dirname "$INP")/"
OUTD="${2:-$ROOT/results/$(basename "$(dirname "$INP")")}"
MT="$ROOT/config/inp_material_table.txt"
EPSF="$ROOT/config/EPS-Parameters.txt"
EXE="$ROOT/build/Top3D"
if [ ! -x "$EXE" ]; then echo "Top3D not found. Run: cd build && bash build.sh"; exit 1; fi
mkdir -p "$OUTD"
echo "[Top3D] input=$INP  out=$OUTD"
"$EXE" "$INP" "$MT" "$OUTD" "$MASKD" "$EPSF"
