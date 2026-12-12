#!/bin/bash
# Perfil de KokkosAtriumRheologyPETSc (fluido viscoelástico de Owens, TVE) en
# la GPU: cuánto se va en reología (kernels de vértice), ensamblaje y solver,
# y qué solver lineal es más rápido. Unos 10-20 min en Coarse.mesh.
#
# Uso (en pc9):  bash examples/Kokkos/Heart/perfil_reologia.sh            -> ~/runs/perfil_reologia/
# Variables: MESH (Coarse.mesh), STEPS (60 pasos de 1 ms), FLUID (TVE).
# Argumentos: configuraciones a correr (por defecto base generic base_tol6
# schur_gamg_reuse schur_gamg_tol6); ver CONFIG. En el paso 10, base compara
# el ensamblaje fusionado con el genérico (líneas [assembly]); la comparación
# arma el sistema dos veces y no cabe en la GPU junto con Schur + GAMG.
set -uo pipefail
export LC_ALL=C # punto decimal en awk y en t_end
PREFIX=${PREFIX:-$HOME/gpu}
[ -f "$PREFIX/env.sh" ] && source "$PREFIX/env.sh"
BUILD=${BUILD:-$PREFIX/rodin/build-cuda}
MESH=${MESH:-$PREFIX/meshes/Coarse.mesh}
STEPS=${STEPS:-60}
FLUID=${FLUID:-TVE}
OUT=${OUT:-$HOME/runs/perfil_reologia}
BIN=$BUILD/examples/Kokkos/Heart/KokkosAtriumRheologyPETSc
mkdir -p "$OUT" && cd "$OUT" || exit 1

cmake --build "$BUILD" -j "$(nproc)" --target KokkosAtriumRheologyPETSc > build.log 2>&1 \
  || { tail -30 build.log; echo "no compila"; exit 1; }
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
git -C "$PREFIX/rodin" log -1 --format='%h %s' | cut -c1-80

# t_end corta el ciclo; ramp=0 para que el flujo no sea casi nulo.
COMMON="$MESH fluid=$FLUID cycles=1 steps=850 t_end=$(awk "BEGIN{print $STEPS*0.001}") ramp=0 output_every=100000 checkpoint_every=100000"

run() { # nombre, opciones de PETSc
  local name=$1; shift
  echo; echo "== $name: $*"
  local start=$SECONDS
  "$BIN" $COMMON output="$name" -log_view ":$name.log_view" -log_view_gpu_time "$@" \
    > "$name.out" 2>&1 || { tail -5 "$name.out"; return; }
  echo "  total $((SECONDS - start)) s"
  grep -F '[assembly]' "$name.out" | sed 's/^/  /'
  tail -1 "$name.out"
  # Medias por paso sin los 5 primeros (arranque, patrón COO, compilación JIT).
  awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} NR>6{n++; r+=$c["rheology"]; a+=$c["assembly"]; s+=$c["solve"]; it+=$c["iterations"]}
    END{printf "  por paso: reologia %.4f s  ensamblaje %.4f s  solver %.4f s  iteraciones %.0f\n", r/n, a/n, s/n, it/n}' "$name.csv"
  grep -E '^(KSPSolve|PCSetUp|PCApply|MatMult |MatSetPreallCOO|MatSetValuesCOO|VecMDot|MatAssemblyEnd)' "$name.log_view" \
    | awk '{printf "  %-18s n=%-7s t=%-10s\n", $1, $2, $4}'
  grep -iE 'CpuToGpu|GpuToCpu' "$name.log_view" | head -2 | sed 's/^/  /'
}

# Uno o más nombres como argumentos corren solo esas configuraciones.
SCHUR="-ksp_type fgmres -ksp_gmres_restart 100 -pc_type fieldsplit -pc_fieldsplit_type schur
  -pc_fieldsplit_schur_fact_type lower -pc_fieldsplit_schur_precondition selfp
  -fieldsplit_u_ksp_type preonly -fieldsplit_p_ksp_type preonly"
REUSE="-fieldsplit_u_pc_gamg_reuse_interpolation true -fieldsplit_p_pc_gamg_reuse_interpolation true"
declare -A CONFIG=(
  [base]="check_assembly=10"                          # BiCGStab(4) + Jacobi, tol 1e-8
  [generic]="assembly=generic"                        # ensamblaje genérico de Rodin
  [base_tol6]="tolerance=1e-6"
  [schur_gamg]="pc_lag=10 $SCHUR -fieldsplit_u_pc_type gamg -fieldsplit_p_pc_type gamg"
  [schur_gamg_reuse]="pc_lag=50 $SCHUR -fieldsplit_u_pc_type gamg -fieldsplit_p_pc_type gamg $REUSE"
  [schur_gamg_tol6]="tolerance=1e-6 pc_lag=50 $SCHUR -fieldsplit_u_pc_type gamg -fieldsplit_p_pc_type gamg $REUSE"
)
for name in ${@:-base generic base_tol6 schur_gamg_reuse schur_gamg_tol6}; do
  run "$name" ${CONFIG[$name]}
done

echo; echo "Listo. Pegar en el chat todo lo de arriba (o: tail -n +1 $OUT/*.out | grep -v Step)."
