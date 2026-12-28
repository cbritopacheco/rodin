#!/bin/bash
# Termina en la 5090 los casos de la campaña de pared móvil que cayeron por el
# solver lineal. Compila la rama COPOS en una carpeta aparte (~/gpu/rodin_schur:
# no toca la que ya corría), comprueba con el caso p07, que caía en el paso 194,
# que solver=schur pasa de ahí, y solo entonces sigue la campaña. Los casos
# listos se saltan y los demás siguen desde su último ciclo guardado.
export LC_ALL=C
G=$HOME/gpu; OLD=$G/rodin; NEW=$G/rodin_schur; B=$NEW/build-cuda
RUNS=$HOME/runs/surrogado_pared; T=$HOME/runs/prueba_schur
SAVE=$HOME/pared_respaldo/antes_de_schur
BIN=$B/copos/bin/KokkosAtriumThrombosisPETSc
CASE=p07; T_END=0.25; STEPS=250
log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
source "$G/env.sh" || die "no encuentro $G/env.sh"
pgrep -f '[K]okkosAtriumThrombosisPETSc' > /dev/null && die "ya hay una corrida en marcha"
mkdir -p "$T" "$SAVE"
cp -n "$RUNS"/coarse/*_indices.csv "$RUNS"/coarse/dataset_surrogado.csv "$SAVE/" 2> /dev/null

log "código nuevo en $NEW"
git -C "$OLD" fetch --quiet origin COPOS || die "no pude bajar la rama COPOS"
REV=$(git -C "$OLD" rev-parse FETCH_HEAD)
git -C "$OLD" cat-file -e "$REV:copos/solvers/atrium/gpu/fsi/wallblock.inc" 2> /dev/null \
  || die "la rama COPOS de GitHub aún no tiene solver=schur: falta subir el bundle nuevo"
if [ -d "$NEW" ]; then
  git -C "$NEW" checkout --quiet --detach "$REV" || die "no pude actualizar $NEW"
else
  GIT_LFS_SKIP_SMUDGE=1 git -C "$OLD" worktree add --quiet --detach "$NEW" "$REV" || die "no pude crear $NEW"
fi
git -C "$NEW" submodule update --init --recursive > "$T/submodulos.log" 2>&1 \
  || die "submódulos: ver $T/submodulos.log"

log "compilando (ver $T/compilar.log)"
# Los mismos compiladores y bibliotecas de la compilación que ya funcionaba.
cached() { sed -n "s/^$1:[A-Z]*=//p" "$OLD/build-cuda/CMakeCache.txt" | head -1; }
cmake -S "$NEW" -B "$B" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="$(cached CMAKE_C_COMPILER)" -DCMAKE_CXX_COMPILER="$(cached CMAKE_CXX_COMPILER)" \
  -DCMAKE_PREFIX_PATH="$G/kokkos-install;$G/cudss;$G/petsc" -DPETSc_DIR="$G/petsc" \
  -DCUDAToolkit_ROOT="$(cached CUDAToolkit_ROOT)" \
  -DRODIN_USE_KOKKOS=ON -DRODIN_USE_CUDSS=ON -DRODIN_USE_PETSC=ON -DRODIN_USE_MPI=ON \
  -DRODIN_BUILD_EXAMPLES=ON -DRODIN_BUILD_UNIT_TESTS=OFF -DRODIN_BUILD_MANUFACTURED_TESTS=OFF \
  -DRODIN_BUILD_BENCHMARKS=OFF -DRODIN_INSTALL_RESOURCES=OFF -DRODIN_MULTITHREADED=OFF \
  -DRODIN_CODE_COVERAGE=OFF > "$T/configurar.log" 2>&1 || { tail -15 "$T/configurar.log"; die "no configura"; }
cmake --build "$B" -j 4 --target KokkosAtriumThrombosisPETSc > "$T/compilar.log" 2>&1 \
  || { grep -a -m5 "error" "$T/compilar.log"; tail -5 "$T/compilar.log"; die "no compila"; }
# Solo avisa: si faltara un kernel de verdad, la prueba de abajo aborta.
bash "$NEW/dev/check_device_kernels.sh" "$BIN" || log "aviso: no pude confirmar el registro de los kernels"

C=$NEW/copos/solvers/atrium/gpu
log "prueba: $CASE hasta $T_END s con solver=schur (antes caía en el paso 194)"
KEYS=$(awk -F, -v id=$CASE 'NR == 1 { for (i = 1; i <= NF; ++i) n[i] = $i; next }
  $1 == id { for (i = 1; i <= NF; ++i) if (n[i] ~ /^(p_in|lv_stiffness|eta_zero|eta_inf|cy_lambda|cy_n|cy_a|period|wall_a|wall_af|mitral_scale)$/) {
    printf "%s=%s ", n[i], $i; if (n[i] == "period") printf "steps=%d ", int($i / 0.01 + 0.5) * 10 } }' \
  "$C/casos_surrogado_pared.csv")
# shellcheck disable=SC2086
( cd "$T" && PETSC_OPTIONS="-use_gpu_aware_mpi 0" "$BIN" "$ATRIUM_MESH" output=prueba $KEYS fluid=CY order=1 \
    wall=membrane species=0 cycles=1 t_end=$T_END solver=schur max_iterations=2000 output_every=1000 \
    > prueba.log 2>&1 < /dev/null )
awk -F, -v need=$STEPS 'NR == 1 { for (i = 1; i <= NF; ++i) { if ($i == "iterations") k = i; if ($i == "solve") s = i }; next }
  { ++n; it += $k; t += $s; if ($k > m) m = $k }
  END { printf "    %d de %d pasos, %.0f iteraciones por paso (máximo %d), %.3f s por solve\n", n, need, it / (n ? n : 1), m, t / (n ? n : 1)
        exit n < need }' "$T/prueba.csv" \
  || { tail -5 "$T/prueba.log" | cut -c1-300; die "la prueba no pasó: la campaña NO se lanzó"; }

log "la prueba pasó; sigue la campaña"
cd "$C" && BIN=$BIN BUILD=$B PC=schur exec ./run_surrogado_pared.sh
