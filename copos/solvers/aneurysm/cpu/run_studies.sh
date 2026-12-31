#!/bin/bash
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
#
# Studies of the CPU program of the artery with an aneurysm that are too long for
# ctest. Each one prints its table; README.md has the numbers of the last run.
#
#   run_studies.sh <bin> <meshes> <results> robin
#       The pressure wave of the tube with the Robin coefficient at 0.1, 1 and 10
#       times the impedance of the wave, plain and with the quasi-Newton step, and
#       with half the time step and two other lengths of the pulse (5 minutes).
#
#   run_studies.sh <bin> <meshes> <results> fine
#       The checks of the straight tube on tube_h050 (Poiseuille, the windkessel and
#       the viscoelastic blood), for their convergence with the mesh (15 minutes).
#       <meshes> must hold tube_h050.mesh:
#       make_aneurysm_mesh.py --shape tube --out tube_h050.mesh --h 0.5
#
#   run_studies.sh <bin> <meshes> <results> beat
#       A whole beat of the sacs H and S with the three laws on bif_h090 (1 hour).
#
# <bin> is the folder of the programs of the build tree, copos/bin, and <meshes> the
# one of the meshes, copos/solvers/aneurysm/meshes in the build tree.
set -euo pipefail
if [ $# -ne 4 ]; then
  sed -n '7,25p' "$0"
  exit 1
fi
bin=$1
meshes=$2
results=$3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$results"
case $4 in
  robin)
    "$bin/TestAneurysmFSI" robin "$meshes" "$results"
    ;;
  fine)
    for check in tube elastic limit; do
      "$bin/TestAneurysmFSI" $check "$meshes" "$results/h050" tube_h050 || true
    done
    ;;
  beat)
    for sac in H S; do
      for law in N CY VE; do
        "$bin/AneurysmFSI" -aneurysm_mesh "$meshes/bif_h090.mesh" -aneurysm_sac $sac \
          -aneurysm_rheology $law -aneurysm_results "$results/beat" \
          > "$results/beat_${sac}_${law}.log" 2>&1
        tail -n 3 "$results/beat_${sac}_${law}.log"
      done
    done
    ;;
  *)
    echo "Unknown study $4: robin, fine or beat."
    exit 1
    ;;
esac
