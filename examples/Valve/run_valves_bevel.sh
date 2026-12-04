#!/usr/bin/env bash
# run_valves_bevel.sh
#
# Final seat design "bevel" (make_meshes.py --seat bevel; seat_plan.py draws
# it): the CAD groove with vertical walls over most of its depth, a 20 deg
# lead-in bevel to the bore on both sides (edges with the bore and with the
# wall rounded) and 45 deg bevels at the floor corners (knife tip bevelled
# alike). FPC16 and FPC8 at 25, 50, 75 and 100 %
# opening, pulp as a Bingham plastic, flow rates of the specification (FPC8
# 188.8 m^3/h, FPC16 873 m^3/h), atmospheric outlet, PSPG tau without its
# 2/dt term (TAU_P_DT_FACTOR=0, see run_valves_seat100.sh). All the FPC16
# cases first, then, once they have all finished, all the FPC8 ones.
# Meshes (resources/examples/Valve/seat/):
#   python3 make_meshes.py FPC8.stp FPC16.stp --only FPC16 --openings 25,50,75,100 \
#       --seat bevel --hm 0.032 --wake-end 4.5 --hs 0.0046 --outdir seat
#   python3 make_meshes.py FPC8.stp FPC16.stp --only FPC8 --openings 25,50,75,100 \
#       --seat bevel --hm 0.032 --wake-end 4.5 --hs 0.006 --outdir seat
#
# Usage (pc9, without conda; finished cases are skipped on a relaunch):
#   NP=80 NJOBS=4 OUT_DIR=~/valve_seat/runs_bevel bash examples/Valve/run_valves_bevel.sh
# NP is the total number of processes, NJOBS the cases at the same time
# (80/4 = 20 processes per case).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export OPENINGS="${OPENINGS:-25 50 75 100}"
export PRESSURE_OPENINGS="${PRESSURE_OPENINGS:-}"
export Q_FPC8="${Q_FPC8:-188.8}"
export Q_FPC16="${Q_FPC16:-873}"
export TAU_P_DT_FACTOR="${TAU_P_DT_FACTOR:-0}"
export NP="${NP:-80}"
export NJOBS="${NJOBS:-4}"
export OUT_DIR="${OUT_DIR:-$PWD/runs_bevel}"

for v in ${BEVEL_VALVES:-FPC16 FPC8}; do
  VALVES="$v-bevel" bash "$SCRIPT_DIR/run_valves_seat.sh" || exit 1
done
