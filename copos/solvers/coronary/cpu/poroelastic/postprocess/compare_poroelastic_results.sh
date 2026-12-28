#!/usr/bin/env bash
#
# Figures and tables of a set of coronary poroelastic runs: 3D haemodynamics,
# sections along the branches, ventricle, 0D-3D coupling and diagnostics.
# Each script writes the list of its files at the top.
#
# Usage: compare_poroelastic_results.sh RESULTS [FIGURES]
#   RESULTS  output of run_poroelastic_scenarios.sh, its _mpi version or
#            run_fsi3d_cases.sh: one folder <geometry>/<scenario> per run
#   FIGURES  default: RESULTS/figures
#
# Environment:
#   PYTHON=python3
#   SKIP_3D=1       only the ventricle, the coupling and the diagnostics
#   CMAME_USETEX=1  typeset with the local LaTeX
#
# Python packages: numpy matplotlib, and for the 3D figures scipy h5py pyvista pillow.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RESULTS="${1:?usage: compare_poroelastic_results.sh RESULTS [FIGURES]}"
FIGURES="${2:-$RESULTS/figures}"
PYTHON="${PYTHON:-python3}"

SCRIPTS=(render_3d.py sections_3d.py plot_poroelastic.py)
[[ "${SKIP_3D:-0}" == "1" ]] && SCRIPTS=(plot_poroelastic.py)
export PYVISTA_OFF_SCREEN=true
# Through ssh -X, VTK would draw on the screen of the other computer and stop.
unset DISPLAY
for script in "${SCRIPTS[@]}"; do
  echo "== $script"
  "$PYTHON" "$HERE/$script" "$RESULTS" "$FIGURES"
done
