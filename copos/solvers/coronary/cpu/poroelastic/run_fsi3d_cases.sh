#!/usr/bin/env bash
#
# Coronary FSI (monolithic Newton-GMRES) coupled to the 0D poroelastic LV with
# the physiological parameter set of PoroelasticLV.h (EF 60 %, 120/80 mmHg).
# The cases run ONE AFTER THE OTHER, each with RANKS MPI processes and
# iterative linear solvers (no MUMPS):
#
#   healthy          reference
#   aortic_stenosis  severe aortic valve stenosis, K_ar x 0.05 (gradient ~61 mmHg)
#   hyperviscosity   blood viscosity x 1.6 (3D flow, terminals, pores, systemic)
#   lvh              concentric hypertrophy: h0 x 1.35, c0 x 2.5, C0 x 0.6, K x 0.5
#
# These are the severe-stenosis, high-viscosity and hypertrophy cases of the
# 0D study (run_0d_study.sh). The fluid and the solid meshes are both
# partitioned over all RANKS ranks: every rank holds one fluid and one solid
# part, so RANKS=60 gives 60 fluid and 60 solid subdomains.
#
# Usage (from anywhere, on pc9):
#   copos/solvers/coronary/cpu/poroelastic/run_fsi3d_cases.sh
#   CASES="healthy lvh" RANKS=60 copos/solvers/coronary/cpu/poroelastic/run_fsi3d_cases.sh
#
# Environment:
#   RODIN         repository root        (default: three levels above this script)
#   BUILD         build directory        (default: $RODIN/build)
#   MPIRUN        MPI launcher           (default: mpirun)
#   RANKS         MPI ranks per case     (default: 60)
#   CASES         cases, run in order    (default: healthy aortic_stenosis hyperviscosity lvh)
#   GEOMETRY      nostenosis|stenosis80  (default: nostenosis)
#   CYCLES        cardiac cycles per case (default: 3)
#   DT            time step [s]          (default: 1e-3)
#   OUTPUT_EVERY  XDMF snapshot stride   (default: 20 steps)
#   SOLVERS       iterative|direct       (default: iterative; direct = MUMPS)
#   OUT           output root            (default: $RODIN/results/coronary_fsi3d)
#   TARGET        executable             (default: CoronaryArtery_Monolithic_PoroElastic_MPI)
#   BUILD_FIRST=1 rebuild the target before running
#   MPI_EXTRA     extra launcher options
#   EXTRA         extra PETSc options for every case
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RODIN="${RODIN:-$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)}"
BUILD="${BUILD:-$RODIN/build}"
MPIRUN="${MPIRUN:-mpirun}"
RANKS="${RANKS:-60}"
CASES="${CASES:-healthy aortic_stenosis hyperviscosity lvh}"
GEOMETRY="${GEOMETRY:-nostenosis}"
CYCLES="${CYCLES:-3}"
DT="${DT:-1e-3}"
OUTPUT_EVERY="${OUTPUT_EVERY:-20}"
SOLVERS="${SOLVERS:-iterative}"
OUT="${OUT:-$RODIN/results/coronary_fsi3d}"
TARGET="${TARGET:-CoronaryArtery_Monolithic_PoroElastic_MPI}"
MPI_EXTRA="${MPI_EXTRA:-}"
EXTRA="${EXTRA:-}"
EXE="$BUILD/copos/bin/$TARGET"

if [[ "${BUILD_FIRST:-0}" == "1" ]]; then
  cmake --build "$BUILD" --target "$TARGET" -j 16
fi
[[ -x "$EXE" ]] || {
  echo "Missing executable: $EXE (configure with -DRODIN_USE_MPI=ON, or BUILD_FIRST=1)"
  exit 1
}

case "$GEOMETRY" in
  nostenosis) PREFIX=NoStenosis ;;
  stenosis80) PREFIX=Stenosis80 ;;
  *) echo "GEOMETRY must be nostenosis or stenosis80"; exit 1 ;;
esac

# Linear solvers. Fluid (P1/P1 + PSPG saddle point) and wall (graded Yeoh,
# Newton): restarted GMRES with overlapping additive Schwarz and ILU(1)
# blocks. The tolerances are tight because both solves enter the
# Jacobian-free outer GMRES (relative tolerance 1e-4). The preconditioners are
# built once per operator and reused by every solve of the step.
case "$SOLVERS" in
  iterative)
    SOLVER_OPTS=(
      -coronary_fluid_ksp_type gmres -coronary_fluid_ksp_gmres_restart 200
      -coronary_fluid_ksp_rtol 1e-9 -coronary_fluid_ksp_max_it 3000
      -coronary_fluid_pc_type asm -coronary_fluid_pc_asm_overlap 1
      -coronary_fluid_sub_pc_type ilu -coronary_fluid_sub_pc_factor_levels 1
      -coronary_solid_ksp_type gmres -coronary_solid_ksp_gmres_restart 200
      -coronary_solid_ksp_rtol 1e-9 -coronary_solid_ksp_max_it 3000
      -coronary_solid_pc_type asm -coronary_solid_pc_asm_overlap 1
      -coronary_solid_sub_pc_type ilu -coronary_solid_sub_pc_factor_levels 1
      -options_left 0
    ) ;;
  direct) SOLVER_OPTS=() ;;
  *) echo "SOLVERS must be iterative or direct"; exit 1 ;;
esac

mkdir -p "$OUT/meshes"
for part in Fluid Solid; do
  gz="$SCRIPT_DIR/meshes/$PREFIX$part.mesh.gz"
  [[ -f "$gz" ]] || { echo "Missing $gz"; exit 1; }
  gzip -dc "$gz" > "$OUT/meshes/$PREFIX$part.mesh"
done

if "$MPIRUN" --version 2>&1 | grep -qi "open mpi\|open-rte\|prrte"; then
  BIND=(--bind-to core --map-by core)
else
  BIND=(-bind-to core)
fi
NSTEPS=$(python3 -c "print(round($CYCLES * 0.85 / $DT))")
read -r -a LIST <<< "$CASES"

echo "Rodin: $RODIN   executable: $TARGET   solvers: $SOLVERS"
echo "Cases (sequential): ${LIST[*]}   geometry: $GEOMETRY   ranks: $RANKS on $(nproc --all) cores"
echo "Steps per case: $NSTEPS (dt=$DT, $CYCLES cycles), XDMF every $OUTPUT_EVERY   Output: $OUT"

status=0
for name in "${LIST[@]}"; do
  dir="$OUT/$GEOMETRY/$name"
  mkdir -p "$dir"
  echo "[$(date '+%F %T')] $name: started, log $dir/run.log"
  # shellcheck disable=SC2086
  if (
    cd "$dir"
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
    exec "$MPIRUN" "${BIND[@]}" -n "$RANKS" $MPI_EXTRA "$EXE" \
      -coronary_scenario "$name" \
      -coronary_results_dir "$dir" \
      -coronary_fluid_mesh "$OUT/meshes/${PREFIX}Fluid.mesh" \
      -coronary_solid_mesh "$OUT/meshes/${PREFIX}Solid.mesh" \
      -coronary_dt "$DT" \
      -coronary_nsteps "$NSTEPS" \
      -coronary_output_every "$OUTPUT_EVERY" \
      "${SOLVER_OPTS[@]}" $EXTRA
  ) > "$dir/run.log" 2>&1; then
    echo "[$(date '+%F %T')] $name: finished"
  else
    echo "[$(date '+%F %T')] $name: FAILED (see $dir/run.log); continuing with the next case"
    status=1
  fi
done
exit $status
