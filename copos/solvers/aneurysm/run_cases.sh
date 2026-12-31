#!/bin/bash
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
#
# The six cases of an artery with an aneurysm, sacs H and S with the blood N, CY and
# VE, and one of them on a coarser and a finer mesh for the sensitivity to the mesh.
#
#   run_cases.sh check      ten steps of N of what "all" runs: its meshes and sacs
#   run_cases.sh cases      the six cases on the medium mesh
#   run_cases.sh meshes     the case of the sensitivity on the coarse and the fine mesh
#   run_cases.sh all        cases and meshes
#   run_cases.sh summary    the tables of what has finished
#
# A case that has finished with the same program, options and mesh is not run again, so
# the script can be stopped and started. A program built again with the same name does not
# count as another one: use another RESULTS. Settings, from the environment:
#
#   BIN         folder of the programs, <build>/copos/bin           (looked for)
#   PROGRAM     KokkosAneurysmFSI (device) or AneurysmFSI (host)    (the first found)
#               Only AneurysmFSI writes the wall shear stress, see below
#   MESHES      folder of coarse.mesh, medium.mesh and fine.mesh,   (meshes/anr106)
#               which can be .mesh.gz
#   RESULTS     folder of the results                               (./results_aneurysm)
#   SACS, LAWS  cases                                               ("H S", "N CY VE")
#   MESH_SACS, MESH_LAWS  cases on the coarse and the fine mesh     ("S", "VE")
#   BEATS, DT   beats of 0.85 s and time step (s)                   (3, 1e-3)
#   STEPS       steps of a case                    (BEATS whole beats of round(0.85 / DT))
#   SAVE_EVERY  steps between fields, 0 for none                    (50)
#   JOBS        cases run at the same time                           (1)
#   THREADS     threads of a case on the coarse, medium and fine mesh ("1 1 1")
#   EXTRA       more options for the program                        (none)
#   WALL        options of the wall of the artery, see below      (0.30 mm thick)
#
# A case leaves in RESULTS/<mesh> its history and its energy, a line per step, and the
# fields every SAVE_EVERY steps. What a run of the same case had left there is removed
# first, so every file of a case is of its last run.
#
# Only AneurysmFSI, the program of the host, writes what tells one blood from another:
# rheology_<sac>_<law>.csv (a line per step: shear stress of the wall, shear rate,
# viscosity and elastic stress of the blood), and at the end of each beat a line of
# beats_<sac>_<law>.csv and indices_<sac>_<law>_beat<k>.vtk (TAWSS, OSI, RRT and ECAP).
# The script takes the program of the device when both are in BIN, and says at its start
# that the results will not have those files: PROGRAM=AneurysmFSI asks for them.
# EXTRA="-aneurysm_indices_steps 100" takes windows of 100 steps for a beat, to try the
# files in a short run; the device program does nothing with it, so the script stops.
# "summary" adds to its tables the last window that is a beat long, when the results
# have one, and says so when it is not the beat of the other rows.
#
# The sensitivity takes the softer sac, which moves the most, with the blood that has
# every term. MESH_SACS="H S" MESH_LAWS="N CY VE" runs the six cases on the three meshes.
#
# A program is one process, with threads in part of its work. On a server with 60 free
# cores, JOBS=8 THREADS="2 6 12" runs everything at once: 6 x 6 + 2 + 12 threads. The
# state of the wall under the reference pressure is computed first, once for each mesh
# and sac.
#
# Units. The meshes are in millimetres and -aneurysm_mesh_scale 1e-3 turns them into
# metres; everything else, options and results, is in SI.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
MESHES=${MESHES:-$here/meshes/anr106}
if [ -d "$MESHES" ]; then
  MESHES=$(cd "$MESHES" && pwd)
fi
RESULTS=${RESULTS:-$PWD/results_aneurysm}
SACS=${SACS:-H S}
LAWS=${LAWS:-N CY VE}
MESH_SACS=${MESH_SACS:-S}
MESH_LAWS=${MESH_LAWS:-VE}
BEATS=${BEATS:-3}
DT=${DT:-1e-3}
SAVE_EVERY=${SAVE_EVERY:-50}
JOBS=${JOBS:-1}
EXTRA=${EXTRA:-}

# Wall of the parent artery: a thickness of 0.30 mm with the modulus of 3 MPa of the
# program. Histology gives 0.25 +/- 0.04 mm for 14 middle cerebral arteries of 2.8 mm
# of lumen (Gutierrez et al., Neuropathology 33, 2013, table 1), and the consensus of
# Mandell et al. (AJNR 38, 2017) 0.2 to 0.3 mm, a tenth of the lumen; the inlet here is
# 2.74 mm. With it the lumen changes its volume in a beat of 27 mmHg of pulse by 2.2 %
# with the sac H and 3.6 % with the sac S (coarse mesh), and 4.2 +/- 2.0 % is measured
# in vivo (Kuroda et al., Stroke 43, 2012). The artery of Sanchez et al. (AJNR 35,
# 2014), 0.60 mm, was made stiff on purpose and changes it by 1.1 % with H and 1.7 %
# with S: WALL=" " leaves it. A thinner or softer artery is not preloaded today: from
# rest to the pressure the wall next to the neck then moves by a quarter of a diameter
# and the search of the unloaded shape stalls.
WALL=${WALL:-"-aneurysm_artery_thickness 0.30e-3"}
read -r threads_coarse threads_medium threads_fine <<< "${THREADS:-1 1 1}"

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

# check_program: says what the program found does not write, and stops when EXTRA has
# an option of those outputs, which the program would read and not use.
check_program() {
  local option
  if [ "$(basename "$SOLVER")" = AneurysmFSI ]; then
    return 0
  fi
  echo "$(basename "$SOLVER") does not write the wall shear stress nor the rheology" \
    "(rheology_, beats_, indices_): PROGRAM=AneurysmFSI writes them"
  for option in -aneurysm_indices_steps -aneurysm_low_shear; do
    case " $EXTRA " in
      *" $option "*)
        echo "EXTRA has $option, which only AneurysmFSI uses: give PROGRAM=AneurysmFSI" >&2
        exit 1
        ;;
    esac
  done
}

count_tetrahedra() {
  awk 'found { print $1; exit } $1 == "Tetrahedra" { found = 1 }' "$MESHES/$1.mesh"
}

# describe_mesh <mesh>: what tells a mesh from another one with the same name.
describe_mesh() {
  echo "mesh $(cksum < "$MESHES/$1.mesh") tetrahedra $(count_tetrahedra "$1")"
}

# run_solver <mesh> <sac> <law> <folder> <log> <option>...
# WINDKESSELS, WALL and EXTRA are words without spaces inside: they are split on purpose.
run_solver() {
  local mesh=$MESHES/$1.mesh sac=$2 law=$3 folder=$4 log=$5
  local threads=threads_$1
  shift 5
  # The threads are not tied to cores: two programs would take the same ones.
  OMP_NUM_THREADS=${!threads} OPENBLAS_NUM_THREADS=${!threads} OMP_PROC_BIND=false \
    "$SOLVER" -aneurysm_mesh "$mesh" -aneurysm_mesh_scale 1e-3 -aneurysm_sac "$sac" \
    -aneurysm_rheology "$law" -aneurysm_dt "$DT" -aneurysm_results "$folder" \
    $WINDKESSELS $WALL $EXTRA "$@" > "$log" 2>&1
}

# prepare_wall <mesh> <sac>: the state of the wall under the reference pressure, from a
# run of one step. All the laws read it. One made with another mesh or EXTRA is put aside.
prepare_wall() {
  local folder=$RESULTS/$1 start=$SECONDS state origin
  state=$folder/preload_$2
  origin="$(describe_mesh "$1") $(echo $WALL $EXTRA)"
  mkdir -p "$folder/start_$2"
  if [ -f "$state.bin" ]; then
    if [ "$(cat "$state.from" 2>/dev/null)" = "$origin" ]; then
      return 0
    fi
    mv "$state.bin" "$state.old"
  fi
  if [ -f "$folder/start_$2/preload_$2.bin" ]; then
    mv "$folder/start_$2/preload_$2.bin" "$folder/start_$2/preload_$2.old"
  fi
  if run_solver "$1" "$2" N "$folder/start_$2" "$folder/start_$2/run.log" \
      -aneurysm_steps 1; then
    mv "$folder/start_$2/preload_$2.bin" "$state.bin"
    echo "$origin" > "$state.from"
    echo "$1 $2: state of the wall in $((SECONDS - start)) s"
  else
    echo "$1 $2: the state of the wall FAILED, the end of its log:"
    tail -n 5 "$folder/start_$2/run.log"
    return 1
  fi
}

# run_case <mesh> <sac> <law>
run_case() {
  local folder=$RESULTS/$1 name=$2_$3 start=$SECONDS record
  record="$(describe_mesh "$1")
program $(basename "$SOLVER")
options sac $2 law $3 dt $DT steps $STEPS save $SAVE_EVERY $(echo $WINDKESSELS $WALL $EXTRA)"
  if [ "$(cat "$folder/$name.done" 2>/dev/null)" = "$record" ]; then
    echo "$1 $2 $3: done before"
    return 0
  fi
  if [ ! -f "$folder/preload_$2.bin" ]; then
    echo "$1 $2 $3: not run, it has no state of the wall"
    return 1
  fi
  # What an earlier run of the case left: a shorter run, or one of the device program,
  # which does not write all of them, would leave them next to its own files.
  rm -f "${folder:?}/${name:?}.done" "$folder/beats_$name.csv" \
    "$folder/rheology_$name.csv" "$folder/indices_$name"_beat*.vtk \
    "$folder/fields_$name"_wall_*.vtk "$folder/fields_$name"_fluid.*
  echo "$1 $2 $3: started $(date +%H:%M), log $folder/$name.log"
  if run_solver "$1" "$2" "$3" "$folder" "$folder/$name.log" \
      -aneurysm_steps "$STEPS" -aneurysm_save_every "$SAVE_EVERY"; then
    echo "$record" > "$folder/$name.done"
    echo "$1 $2 $3: finished in $((SECONDS - start)) s"
  else
    echo "$1 $2 $3: FAILED, the end of its log:"
    tail -n 5 "$folder/$name.log"
    return 1
  fi
}

# start_job <command>...: in the background, when one of the JOBS is free.
start_job() {
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do
    wait -n || failed=1
  done
  "$@" &
}

wait_for_jobs() {
  while [ -n "$(jobs -p)" ]; do
    wait -n || failed=1
  done
}

# unpack_meshes: the .mesh.gz of MESHES go to RESULTS/meshes, which is then MESHES.
unpack_meshes() {
  local archive mesh
  if ! compgen -G "$MESHES/*.mesh.gz" > /dev/null; then
    return 0
  fi
  mkdir -p "$RESULTS/meshes"
  for archive in "$MESHES"/*.mesh.gz; do
    mesh=$RESULTS/meshes/$(basename "$archive" .gz)
    if [ ! -f "$mesh" ] || [ "$archive" -nt "$mesh" ]; then
      gzip -dc "$archive" > "$mesh.part"
      mv "$mesh.part" "$mesh"
    fi
  done
  MESHES=$RESULTS/meshes
}

# run_all <mesh:sacs:laws>..., the sacs and the laws being words between spaces.
run_all() {
  local item mesh sacs sac law
  unpack_meshes
  for item in "$@"; do
    if [ ! -f "$MESHES/${item%%:*}.mesh" ]; then
      echo "There is no $MESHES/${item%%:*}.mesh" >&2
      exit 1
    fi
  done
  for item in "$@"; do
    sacs=${item#*:}
    for sac in ${sacs%%:*}; do
      start_job prepare_wall "${item%%:*}" "$sac"
    done
  done
  wait_for_jobs
  for item in "$@"; do
    mesh=${item%%:*}
    sacs=${item#*:}
    for sac in ${sacs%%:*}; do
      for law in ${item##*:}; do
        start_job run_case "$mesh" "$sac" "$law"
      done
    done
  done
  wait_for_jobs
}

summary() {
  python3 "$here/summarise_cases.py" "$RESULTS"
}

# Whole beats, each of the steps that the program takes for a window of its indices.
STEPS=${STEPS:-$(python3 -c "import math; print($BEATS * math.floor(0.85 / $DT + 0.5))")}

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
    check_program
    STEPS=10 SAVE_EVERY=0 RESULTS=$RESULTS/check
    run_all "coarse:$MESH_SACS:N" "medium:$SACS:N" "fine:$MESH_SACS:N"
    ;;
  cases | meshes | all)
    SOLVER=$(find_program)
    check_program
    echo "$SOLVER, $STEPS steps of $DT s, results in $RESULTS"
    case $1 in
      cases) run_all "medium:$SACS:$LAWS" ;;
      meshes) run_all "coarse:$MESH_SACS:$MESH_LAWS" "fine:$MESH_SACS:$MESH_LAWS" ;;
      all)
        run_all "medium:$SACS:$LAWS" "coarse:$MESH_SACS:$MESH_LAWS" \
          "fine:$MESH_SACS:$MESH_LAWS"
        ;;
    esac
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
