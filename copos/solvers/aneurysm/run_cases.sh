#!/bin/bash
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
#
# The six cases of an artery with an aneurysm, sacs H and S with the blood N, CY and
# VE, and the same cases on a coarser and a finer mesh for the sensitivity to the mesh.
#
#   run_cases.sh check      ten steps of N on the three meshes, both sacs
#   run_cases.sh cases      the six cases on the medium mesh
#   run_cases.sh meshes     the cases on the coarse and the fine mesh
#   run_cases.sh all        cases and meshes
#   run_cases.sh summary    the tables of what has finished
#
# A case that has finished with the same program, options and mesh is not run again, so
# the script can be stopped and started. A program built again with the same name does not
# count as another one: use another RESULTS. Settings, from the environment:
#
#   BIN         folder of the programs, <build>/copos/bin           (looked for)
#   PROGRAM     KokkosAneurysmFSI (device) or AneurysmFSI (host)    (the first found)
#   MESHES      folder of coarse.mesh, medium.mesh and fine.mesh    (that of this script)
#   RESULTS     folder of the results                               (./results_aneurysm)
#   SACS, LAWS  cases                                               ("H S", "N CY VE")
#   MESH_LAWS   laws on the coarse and the fine mesh                (LAWS)
#   BEATS, DT   beats of 0.85 s and time step (s)                   (3, 1e-3)
#   SAVE_EVERY  steps between fields, 0 for none                    (50)
#   JOBS        sacs run at the same time                           (1)
#   EXTRA       more options for the program                        (none)
#
# Units. The meshes are in millimetres and -aneurysm_mesh_scale 1e-3 turns them into
# metres; everything else, options and results, is in SI.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
MESHES=${MESHES:-$here}
if [ -d "$MESHES" ]; then
  MESHES=$(cd "$MESHES" && pwd)
fi
RESULTS=${RESULTS:-$PWD/results_aneurysm}
SACS=${SACS:-H S}
LAWS=${LAWS:-N CY VE}
MESH_LAWS=${MESH_LAWS:-$LAWS}
BEATS=${BEATS:-3}
DT=${DT:-1e-3}
SAVE_EVERY=${SAVE_EVERY:-50}
JOBS=${JOBS:-1}
EXTRA=${EXTRA:-}

# Windkessels, in Pa s/m^3 and m^3/Pa. The mean flow is 2.4e-6 m^3/s (144 ml/min), that
# of a middle cerebral artery: 0.4 m/s in the inlet of 2.74 mm. With the mean pressure
# of the ventricle, 15670 Pa, the resistance of the two outlets together is 6.5e9. It is
# shared by the cube of their diameters, 2.26 and 2.02 mm (Murray): 58 and 42 %. The
# proximal part is a fifth of each one and the time constant of the distal part 1.44 s.
WINDKESSELS=${WINDKESSELS:-"
  -aneurysm_outlet1_proximal 2.24e9 -aneurysm_outlet1_distal 8.97e9
  -aneurysm_outlet1_compliance 1.60e-10
  -aneurysm_outlet2_proximal 3.12e9 -aneurysm_outlet2_distal 1.25e10
  -aneurysm_outlet2_compliance 1.15e-10"}

find_program() {
  local folder program
  for folder in "${BIN:-$PWD/copos/bin}" "$here/../../../build/copos/bin" \
      "$HOME/gpu/rodin_schur/build-cuda/copos/bin"; do
    for program in ${PROGRAM:-KokkosAneurysmFSI AneurysmFSI}; do
      if [ -x "$folder/$program" ]; then
        echo "$folder/$program"
        return
      fi
    done
    if [ -n "${BIN:-}" ]; then
      break
    fi
  done
  echo "No program found: give BIN=<build>/copos/bin" >&2
  return 1
}

count_tetrahedra() {
  awk 'found { print $1; exit } $1 == "Tetrahedra" { found = 1 }' "$MESHES/$1.mesh"
}

# run_case <mesh> <sac> <law>
run_case() {
  local folder=$RESULTS/$1 name=$2_$3 start=$SECONDS mesh state record options
  mkdir -p "$folder"
  # WINDKESSELS and EXTRA are words without spaces inside: they are split on purpose.
  options=(-aneurysm_sac "$2" -aneurysm_rheology "$3" -aneurysm_mesh_scale 1e-3
    -aneurysm_dt "$DT" -aneurysm_steps "$STEPS" -aneurysm_save_every "$SAVE_EVERY"
    $WINDKESSELS $EXTRA)
  mesh="mesh $(cksum < "$MESHES/$1.mesh") tetrahedra $(count_tetrahedra "$1")"
  record="$mesh
program $(basename "$SOLVER")
options ${options[*]}"
  if [ "$(cat "$folder/$name.done" 2>/dev/null)" = "$record" ]; then
    echo "$1 $2 $3: done before"
    return 0
  fi
  # The state of the wall under the reference pressure is of a mesh and a wall: one that
  # was made with others is put aside, and the program computes it again.
  state=$folder/preload_$2
  if [ -f "$state.bin" ] && [ "$(cat "$state.from" 2>/dev/null)" != "$mesh $EXTRA" ]; then
    mv "$state.bin" "$state.old"
  fi
  echo "$mesh $EXTRA" > "$state.from"
  rm -f "${folder:?}/${name:?}.done"
  echo "$1 $2 $3: started $(date +%H:%M), log $folder/$name.log"
  if "$SOLVER" -aneurysm_mesh "$MESHES/$1.mesh" -aneurysm_results "$folder" \
      "${options[@]}" > "$folder/$name.log" 2>&1; then
    echo "$record" > "$folder/$name.done"
    echo "$1 $2 $3: finished in $((SECONDS - start)) s"
  else
    echo "$1 $2 $3: FAILED, the end of its log:"
    tail -n 5 "$folder/$name.log"
    return 1
  fi
}

# run_sac <mesh> <sac> <laws>: one law after another. The first one computes the state
# of the wall under the reference pressure, and the others read it.
run_sac() {
  local law failed=0
  for law in $3; do
    run_case "$1" "$2" "$law" || failed=1
  done
  return $failed
}

# run_all <laws> <mesh>...
run_all() {
  local laws=$1 mesh sac failed=0
  shift
  for mesh in "$@"; do
    if [ ! -f "$MESHES/$mesh.mesh" ]; then
      echo "There is no $MESHES/$mesh.mesh" >&2
      return 1
    fi
  done
  for mesh in "$@"; do
    for sac in $SACS; do
      while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do
        wait -n || failed=1
      done
      run_sac "$mesh" "$sac" "$laws" &
    done
  done
  while [ -n "$(jobs -p)" ]; do
    wait -n || failed=1
  done
  return $failed
}

summary() {
  python3 "$here/summarise_cases.py" "$RESULTS"
}

STEPS=${STEPS:-$(python3 -c "print(round($BEATS * 0.85 / $DT))")}
# One thread for the wall and the host. On a server without a card the device program
# can take more, but never more than there are free cores.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OPENBLAS_NUM_THREADS=1
export OMP_PROC_BIND=${OMP_PROC_BIND:-false}

# Ctrl-C stops the programs too, which run behind this script.
stop() {
  local job
  for job in $(jobs -p); do
    kill "$job" $(pgrep -P "$job") 2>/dev/null || true
  done
  echo "Stopped: the cases that had not finished will run again from the start"
  exit 130
}
trap stop INT TERM

failed=0
case ${1:-} in
  check)
    SOLVER=$(find_program)
    STEPS=10 SAVE_EVERY=0 RESULTS=$RESULTS/check
    run_all N coarse medium fine || failed=1
    ;;
  cases | meshes | all)
    SOLVER=$(find_program)
    echo "$SOLVER, $STEPS steps of $DT s, results in $RESULTS"
    if [ "$1" != meshes ]; then
      run_all "$LAWS" medium || failed=1
    fi
    if [ "$1" != cases ]; then
      run_all "$MESH_LAWS" coarse fine || failed=1
    fi
    summary || true
    ;;
  summary)
    summary
    ;;
  *)
    sed -n '/^# The six cases/,/^set /{/^set /d;s/^# \{0,1\}//;p}' "$0"
    exit 1
    ;;
esac
if [ $failed -ne 0 ]; then
  echo "At least one case failed: see its log above."
  exit 1
fi
