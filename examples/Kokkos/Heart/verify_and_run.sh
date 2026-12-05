#!/bin/bash
# Verifica y corre, en ese orden y sin pausa.
#
#   1. compila y corre los tres tests autónomos (segundos, sin GPU ni Rodin);
#      si alguno falla, NO se compila ni se corre nada;
#   2. recompila KokkosAtriumThrombosisPETSc;
#   3. lanza la etapa A: v2.1 con tau_R como diagnóstico (k_tau = -1, o sea
#      sin tocar la dinámica), SR y FA, una sola dosis.
#
# Uso:
#   nohup bash verify_and_run.sh > ~/tau_A.log 2>&1 &
#   tail -f ~/tau_A.log
#
# Variables: HEART, BUILD, MESH, DIR, y las de run_thrombosis.sh.
# REUSE=<dir>: copia de ahí las etapas de flujo ya hechas (spin_* y cy_*/tve_*)
# en vez de recalcularlas. No copia nada de ptagx_*, así que las especies se
# vuelven a correr siempre.
set -uo pipefail
# El mismo entorno que run_thrombosis.sh: CUDA, Kokkos y PETSc en el PATH. En
# una terminal nueva nvcc no está, y nvcc_wrapper lo busca por nombre.
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
if ! command -v nvcc > /dev/null 2>&1; then
  for c in "$HOME"/gpu/cuda-*/bin /usr/local/cuda/bin; do
    [ -x "$c/nvcc" ] && { export PATH="$c:$PATH"; break; }
  done
fi

HEART=${HEART:-$HOME/gpu/rodin/examples/Kokkos/Heart}
BUILD=${BUILD:-$HOME/gpu/rodin/build-cuda}
MESH=${MESH:-${ATRIUM_MESH:-$HOME/runs/fa/Atrium.mesh}}
DIR=${DIR:-$HOME/runs/tau_A}
FLUID=${FLUID:-CY}
RHYTHMS=${RHYTHMS:-"SR FA"}
DOSES=${DOSES:-"1"}
SPIN=${SPIN:-6}
CYCLES=${CYCLES:-3}
SPECIES=${SPECIES:-600}
V21=${V21:-1}
RESIDENCE=${RESIDENCE:-1}
K_TAU=${K_TAU:--1}
REUSE=${REUSE:-}

say() { echo; echo "===== $* ====="; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -d "$HEART" ] || die "no encuentro $HEART"
[ -f "$MESH" ]  || die "no encuentro la malla $MESH (define MESH o ATRIUM_MESH)"
cd "$HEART" || die "no puedo entrar en $HEART"

# -------------------------------------------------------------- 1. los tests
say "1/3  tests autónomos"
for t in test_v21 test_residence test_chem; do
  [ -f "$t.cpp" ] || die "falta $t.cpp en $HEART"
  g++ -O2 -std=c++17 -I. -o "/tmp/rodin_$t" "$t.cpp" || die "$t no compila"
  out=$("/tmp/rodin_$t") || true
  echo "$out" | sed 's/^/  /'
  echo "$out" | tail -1 | grep -q "all checks passed" \
    || die "$t FALLÓ: no se compila ni se corre nada más"
done
echo
echo "  los tres pasan."

# ------------------------------------------------------------- 2. el solver
say "2/3  recompilando KokkosAtriumThrombosisPETSc"
command -v nvcc > /dev/null 2>&1 \
  || die "no encuentro nvcc: carga ~/gpu/env.sh o agrega CUDA/bin al PATH"
echo "  nvcc: $(command -v nvcc)"
cmake --build "$BUILD" --target KokkosAtriumThrombosisPETSc -j \
  || die "la compilación falló"

BIN=$BUILD/examples/Kokkos/Heart/KokkosAtriumThrombosisPETSc
[ -x "$BIN" ] || die "no quedó el ejecutable en $BIN"
grep -aq "tau_spin" "$BIN" || die "el ejecutable no trae tau_R: ¿compiló otro fuente?"
grep -aq "k_tm_half" "$BIN" || die "el ejecutable no trae la v2.1"
echo "  $BIN trae v2.1 y tau_R."

# ---------------------------------------------------- 3. reutilizar el flujo
mkdir -p "$DIR"
if [ -n "$REUSE" ] && [ -d "$REUSE" ]; then
  ft=$(echo "$FLUID" | tr A-Z a-z)
  n=0
  for r in $RHYTHMS; do
    for f in "spin_$r" "${ft}_$r"; do
      for e in done restart log; do
        [ -f "$REUSE/$f.$e" ] && cp -n "$REUSE/$f.$e" "$DIR/" && n=$((n + 1))
      done
    done
  done
  echo "  reutilizados $n archivos de flujo desde $REUSE (ningún ptagx_*)"
fi

# ------------------------------------------------------------- 4. la corrida
say "3/3  etapa A: v21=$V21, residence=$RESIDENCE, k_tau=$K_TAU"
echo "  malla $MESH"
echo "  salida $DIR"
export V21 RESIDENCE K_TAU FLUID RHYTHMS DOSES SPIN CYCLES SPECIES MESH DIR
exec bash "$HEART/run_thrombosis.sh"
