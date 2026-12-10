#!/bin/bash
# Caso FA de PTAGX-c v2.2 sobre la malla fina, con un barrido de dosis de j_X.
#
#   1. malla fina: la reutiliza si existe; si no, remalla la gruesa a CELLS
#      celdas, graduada hacia la orejuela (como run_v22.sh);
#   2. flujo FA (arranque N y luego FLUID) y, por cada dosis, SPECIES segundos
#      de sangre: lo hace run_thrombosis.sh, que salta lo ya hecho;
#   3. tabla (summary.md) y figuras (show_thrombosis.sh).
#
# Usa el mismo directorio que la etapa fina de run_v22.sh: si esa ya corrió,
# el flujo se reutiliza y sólo se calculan las dosis nuevas.
#
# Uso:
#   nohup bash run_fa_fine.sh > ~/fa_fine.log 2>&1 &
#   tail -f ~/fa_fine.log
#
# Variables: DOSES ("0.3 1 2 3 5 10", en unidades de Kastrup), RHYTHMS ("FA";
# "FA SR" agrega el ritmo sinusal y la ventana de dosis de summary.md), DIR
# (~/runs/v22_fine), FINE_MESH, MESH (gruesa, para remallar), CELLS
# (1500000), RATIO (2.5), FLUID (CY), SPIN (6), CYCLES (3), SPECIES (600 s),
# y las del modelo y los fármacos de run_thrombosis.sh (F_XI, BETA, C_IIA,
# C_XA, HEP_IIA, HEP_XA, WARFARIN, ...), que se pasan tal cual.
set -uo pipefail
PREFIX=${PREFIX:-$HOME/gpu}
[ -f "$PREFIX/env.sh" ] && source "$PREFIX/env.sh"
HEART=${HEART:-$(cd "$(dirname "$0")" && pwd)}
BUILD=${BUILD:-$PREFIX/rodin/build-cuda}
MESH=${MESH:-${ATRIUM_MESH:-$PREFIX/meshes/Coarse.mesh}}
FINE_MESH=${FINE_MESH:-$PREFIX/meshes/Fine15M.mesh}
CELLS=${CELLS:-1500000}
RATIO=${RATIO:-2.5}
REGION=${REGION:-44,188.4,-197.3,13}

export DIR=${DIR:-$HOME/runs/v22_fine}
export DOSES=${DOSES:-"0.3 1 2 3 5 10"}
export RHYTHMS=${RHYTHMS:-FA}
export FLUID=${FLUID:-CY}
export SPIN=${SPIN:-6}
export CYCLES=${CYCLES:-3}
export SPECIES=${SPECIES:-600}
export REGION
export BIN=${BIN:-$BUILD/examples/Kokkos/Heart/KokkosAtriumThrombosisPETSc}

say() { echo; echo "=====[ $* ]====="; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -x "$BIN" ] || die "no encuentro $BIN: correr antes gpu_tests.sh"
grep -aq "transportReact" "$BIN" || die "el ejecutable no es el de la v2.2: correr gpu_tests.sh"

# ------------------------------------------------------------ 1. malla
say "1/3  malla fina"
if [ -f "$FINE_MESH" ]; then
  echo "  $FINE_MESH ya existe, se reutiliza"
else
  REMESH=$BUILD/examples/Kokkos/Heart/KokkosAtriumRemesh
  [ -x "$REMESH" ] || die "no hay malla fina ni remallador ($REMESH)"
  [ -f "$MESH" ] || die "no encuentro la malla gruesa $MESH"
  mkdir -p "$(dirname "$FINE_MESH")"
  "$REMESH" in="$MESH" out="$FINE_MESH" cells="$CELLS" region="$REGION" \
    ratio="$RATIO" || die "el remallado falló"
fi
echo "  $(grep -A1 -m1 '^ *Tetrahedra' "$FINE_MESH" | tail -1 | tr -d ' ') tetraedros"

# -------------------------------------------------- 2. flujo y especies
say "2/3  $RHYTHMS, dosis $DOSES, $FLUID, $SPECIES s de sangre"
nvidia-smi --query-gpu=name,memory.used,memory.total --format=csv,noheader | sed 's/^/  /'
start=$(date +%s)
MESH=$FINE_MESH bash "$HEART/run_thrombosis.sh" || die "run_thrombosis.sh falló"
echo "  $(( ($(date +%s) - start) / 60 )) min"

# ------------------------------------------------------------ 3. resultados
say "3/3  resultados"
bash "$HEART/show_thrombosis.sh" "$DIR" || echo "  las figuras fallaron; la tabla está en $DIR/summary.md"
