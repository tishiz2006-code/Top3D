#!/bin/bash
# =====================================================================
#  Build script of Top3D
#    Compiles the modules (in the order of dependence) and the main
#    program Top3D.f90, and makes the executable build/Top3D.
#  Usage:  cd build && bash build.sh
#  Requires: gfortran
# =====================================================================
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
# macOS: avoid the warning "overriding deployment version" of clang
if [ "$(uname)" = "Darwin" ]; then
  export MACOSX_DEPLOYMENT_TARGET="${MACOSX_DEPLOYMENT_TARGET:-$(sw_vers -productVersion 2>/dev/null)}"
fi
SRC="../../src"           # relative to build/obj, so that a folder name with spaces causes no trouble
BUILD="$HERE/obj"
rm -rf "$BUILD"          # old .mod and .o files are always removed
mkdir -p "$BUILD"
cd "$BUILD"

# order of dependence (a module must be compiled before the modules that use it)
MODS="Kinds Const_topo Pre_types Pre_topo Fluct_field Inp_common Inp_mattab Inp_eps \
Inp_process Inp_mask Pre_mesh Pre_state Pre_loader Inp_dsfile Inp_dsbuild Td6_rec Inp_restart \
Top_cntl Sim_moving_point Sim_common Top_listing Sim_substrate Sim_coat \
Sim_vtk Sim_expose Td5_cell Td5_bridge Td5_utype Td5_orbit Td5_templates Td5_conform \
Td5_layer Td5_sr Td6_partdb Td6_core Td5_tiles Out_vtk Depo_field Etch_field Sim_degenerate Sim_dseg \
Sim_segclean Sim_depo Sim_etch_core Sim_develop Sim_remove Sim_etch_iso Sim_etch_ani Top_sim"

FILES=""
for m in $MODS; do FILES="$FILES $SRC/$m.f90"; done
FILES="$FILES $SRC/Top3D.f90"

echo "[Top3D] compiling modules + main ..."
CCLOG="$BUILD/.compile.log"
if gfortran -O2 -ffree-line-length-none $FILES -o "$HERE/Top3D" 2> "$CCLOG"; then
  grep -v 'overriding deployment version' "$CCLOG" >&2 || true   # only the known harmless warning is removed
  rm -f "$CCLOG"
  echo "[Top3D] build OK -> $HERE/Top3D"
else
  rc=$?
  cat "$CCLOG" >&2          # on failure, all messages are shown
  rm -f "$CCLOG"
  exit $rc
fi
