#!/usr/bin/env bash
# =============================================================================
#  run_protocol.sh -- what a change of the 3D driver has to pass, and what it
#  gained. Four stages, a few minutes in all on a laptop:
#
#    1  kernel     LogConformationTest: exp, Dexp, D2exp, N and its derivatives
#                  against 60-digit central differences.
#    2  jacobian   the Newton matrix of every variant of the formulation against
#                  finite differences of the assembled residual, at a random
#                  state and direction (-al_jacobian_check). A negative control
#                  (-al_newton_d2 0) has to FAIL: it proves the check can see a
#                  missing term.
#    3  benchmark  STEPS time steps on a fixed mesh (quadrature order 2, as in
#                  run_3d.sh): Newton iterations and time
#                  per phase, appended to performance_history.csv. With
#                  BASE_EXE, a driver built from the commit to compare with, both
#                  run and the results have to agree.
#    4  processes  the same flow on 1, 2 and 3 processes. With ASSERT_EXE, a
#                  driver with the assertions of Rodin on (check_sources.sh),
#                  one step of every variant of stage 2 has to run through.
#
#     EXE3D=build/copos/bin/ArterialLesion3D_viscous_logarithmic_implicit \
#       bash run_protocol.sh
#
#  Environment
#     EXE3D     driver to test (default: build/ of this checkout)
#     BASE_EXE  reference driver for stage 3 (default: none)
#     ASSERT_EXE  driver with assertions for stage 4 (default: none)
#     STAGES    default "1 2 3 4"
#     JOBS      simultaneous runs of stages 2 and 4 (default 4)
#     NP        processes of stage 3 (default 2)
#     STEPS     time steps of stage 3 (default 3)
#     TOL       largest relative difference of the results of stages 3 and 4
#               (default 1e-5: the CSV carries six digits)
#     NOTE      free text for the history
#     HISTORY   history file (default performance_history.csv next to this
#               script; empty: do not record)
#     OUT       scratch directory (default: a new temporary one)
#
#  The exit status is the number of failures.
# =============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE" && git rev-parse --show-toplevel)
NAME=ArterialLesion3D_viscous_logarithmic_implicit
EXE3D=$(realpath "${EXE3D:-$ROOT/build/copos/bin/$NAME}")
BASE_EXE=${BASE_EXE:+$(realpath "$BASE_EXE")}
ASSERT_EXE=${ASSERT_EXE:+$(realpath "$ASSERT_EXE")}
STAGES=${STAGES:-1 2 3 4}
JOBS=${JOBS:-4}
NP=${NP:-2}
STEPS=${STEPS:-3}
TOL=${TOL:-1e-5}
NOTE=${NOTE:-}
HISTORY=${HISTORY-$HERE/performance_history.csv}
OUT=${OUT:-$(mktemp -d)}
BENCH_MESH=$ROOT/resources/examples/viscoelastic_fluids/pipe_verification_rf0.5.mesh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Open MPI binds the ranks of every mpirun to the first cores: simultaneous runs
# would share one.
export OMPI_MCA_hwloc_base_binding_policy=none
mkdir -p "$OUT"
echo "driver $EXE3D"
echo "output $OUT"
failures=0

# The blood model of the campaign (fluid R), 20 steps per cycle.
FLUID="-al_fluid gsptt -al_eta_ref 0.00345 -al_eta_p 0.0068 -al_ptt_epsilon 0.5 -al_lambda 0.114
  -al_inlet_developed_conformation 1 -al_re 600 -al_wo 5.5 -al_steps_per_cycle 20 -al_cycles 1 -al_time_order 2"
SOLVER="-ksp_type gmres -ksp_rtol 1e-10 -pc_type lu -pc_factor_mat_solver_type mumps"

# run <exe> <name> <np> options...
run()
{
  local exe=$1 name=$2 np=$3
  shift 3
  mkdir -p "$OUT/$name"
  (cd "$OUT/$name" && mpirun -n "$np" "$exe" -al_xdmf case -al_csv case.csv $FLUID $SOLVER "$@" > run.log 2>&1)
}

python3 "$HERE/make_check_mesh.py" "$OUT/check.mesh" > /dev/null
# The verdict of stage 2, name and options of each variant of the formulation.
VARIANTS=(
  "CONSISTENT   default"
  "CONSISTENT   bdf1            -al_time_order 1"
  "CONSISTENT   quasi_static    -al_dynamic_subscales 0"
  "CONSISTENT   adjoint         -al_adjoint_reaction 1"
  "CONSISTENT   no_dt           -al_subscale_time_residual 0"
  "CONSISTENT   adjoint_no_dt   -al_adjoint_reaction 1 -al_subscale_time_residual 0"
  "CONSISTENT   no_wall         -al_wall_kinematics 0"
  "CONSISTENT   exp             -al_formulation exp"
  "CONSISTENT   exp_no_dt       -al_formulation exp -al_subscale_time_residual 0"
  "CONSISTENT   psi             -al_formulation psi"
  "CONSISTENT   oldroyd_b       -al_fluid sptt -al_ptt_epsilon 0"
  "CONSISTENT   owens           -al_fluid owens"
  "INCONSISTENT control         -al_newton_d2 0")

# ---- 1 ----------------------------------------------------------------------
if [[ " $STAGES " == *" 1 "* ]]; then
  echo "== 1. kernel"
  if ${CXX:-c++} -std=c++20 -O2 -I"${EIGEN_INCLUDE:-/usr/include/eigen3}" -I"$ROOT/copos/include" \
       "$ROOT/copos/benchmarks/arteries/LogConformationTest.cpp" -o "$OUT/kernel" && "$OUT/kernel" > "$OUT/kernel.log"; then
    echo "PASS  $(tail -n 1 "$OUT/kernel.log")"
  else
    echo "FAIL  see $OUT/kernel.log"
    failures=$((failures + 1))
  fi
fi

# ---- 2 ----------------------------------------------------------------------
if [[ " $STAGES " == *" 2 "* ]]; then
  echo "== 2. Jacobian against finite differences (best error of the rows of u, p, psi_D, psi_O)"
  for v in "${VARIANTS[@]}"; do
    read -r _ name options <<< "$v"
    while (( $(jobs -r | wc -l) >= JOBS )); do sleep 1; done
    # Step 2: the subscales and the projections of step 1 enter.
    run "$EXE3D" "jacobian_$name" 1 -al_mesh "$OUT/check.mesh" \
      -al_jacobian_check 2 -al_jacobian_perturbation 0.3 $options &
  done
  wait
  for v in "${VARIANTS[@]}"; do
    read -r expected name _ <<< "$v"
    line=$(grep -a "\[jacobian\] verdict" "$OUT/jacobian_$name/run.log")
    verdict=$(sed 's/.*verdict: \([A-Z]*\).*/\1/' <<< "$line")
    status=PASS
    if [[ "$verdict" != "$expected" ]]; then
      status=FAIL
      failures=$((failures + 1))
    fi
    printf '%s  %-14s %-12s %s\n' "$status" "$name" "${verdict:-no verdict}" "$(sed 's/.*psi_O: //' <<< "$line")"
  done
fi

# ---- 3 ----------------------------------------------------------------------
if [[ " $STAGES " == *" 3 "* ]]; then
  echo "== 3. benchmark: $STEPS steps, $NP processes"
  # One after the other: the times are compared.
  names=()
  for which in ${BASE_EXE:+base} new; do
    exe=$EXE3D
    [[ $which == base ]] && exe=$BASE_EXE
    run "$exe" "bench_$which" "$NP" -al_mesh "$BENCH_MESH" -al_max_steps "$STEPS" -al_trace_newton 1 -al_psi_order 2
    names+=("$OUT/bench_$which")
  done
  commit=$(git -C "$HERE" rev-parse --short HEAD)
  [[ -n $(git -C "$HERE" status --porcelain -- "$HERE/..") ]] && commit=$commit+
  python3 "$HERE/compare_benchmark.py" --tol "$TOL" --steps "$STEPS" --np "$NP" \
    --commit "$commit" --note "$NOTE" --history "$HISTORY" "${names[@]}" || failures=$((failures + 1))
fi

# ---- 4 ----------------------------------------------------------------------
if [[ " $STAGES " == *" 4 "* ]]; then
  echo "== 4. processes and assertions"
  for np in 1 2 3; do
    run "$EXE3D" "processes_$np" "$np" -al_mesh "$OUT/check.mesh" -al_max_steps 6 &
  done
  wait
  for np in 2 3; do
    printf '%s processes: ' "$np"
    python3 "$HERE/compare_benchmark.py" --tol "$TOL" --steps 6 \
      "$OUT/processes_1" "$OUT/processes_$np" | tail -n 1
    [[ ${PIPESTATUS[0]} == 0 ]] || failures=$((failures + 1))
  done
  if [[ -n $ASSERT_EXE ]]; then
    for v in "${VARIANTS[@]}"; do
      read -r _ name options <<< "$v"
      while (( $(jobs -r | wc -l) >= JOBS )); do sleep 1; done
      (run "$ASSERT_EXE" "assert_$name" 1 -al_mesh "$OUT/check.mesh" -al_max_steps 1 $options \
        && touch "$OUT/assert_$name/DONE") &
    done
    wait
    for v in "${VARIANTS[@]}"; do
      read -r _ name _ <<< "$v"
      if [[ -f "$OUT/assert_$name/DONE" ]]; then
        echo "PASS  $name"
      else
        echo "FAIL  $name: $(grep -a -m 1 -oE "[A-Za-z0-9_]+\.h:[0-9]+|Assertion.*failed" "$OUT/assert_$name/run.log" | head -n 1)"
        failures=$((failures + 1))
      fi
    done
  fi
fi

echo "== $failures failure(s)"
exit "$failures"
