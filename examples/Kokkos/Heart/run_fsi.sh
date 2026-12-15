#!/bin/bash
# FA con pared móvil: interacción fluido-estructura sin contracción y luego
# las especies sobre el ciclo del FSI, en GPU.
#
#   1. FSI: la aurícula pasiva (AtriumShell_Wedges_1mm.mesh, u-p, pretensada a
#      la presión de la sangre en reposo) movida por un flujo CY semi-implícito
#      BDF1 con VMS en ALE, acople implícito IQN-ILS. CYCLES ciclos; los últimos
#      RECORD se promedian en fase (la media más la perturbación de cada fase)
#      y se guardan en fsi.cycle: la velocidad en la malla de referencia,
#      U = F^-1 (u - w), cada REPLAY pasos, y la TAWSS.
#   2. Especies: por cada dosis, SPECIES segundos de sangre sobre ese ciclo, sin
#      volver a resolver el flujo (cycle=fsi.cycle).
#
# Se puede relanzar: salta lo que ya esté hecho.
#
# Uso:
#   nohup bash run_fsi.sh > ~/fsi.log 2>&1 &
#
# Variables: DIR (~/runs/fsi), MESH (malla del fluido), WALL (malla de la
# pared, en mm), CYCLES (3), RECORD (2), P_IN (900 Pa, FA), FSI_TOL (1e-3),
# FSI_ITER (20), SPECIES (600 s), DT (0.1 s), REPLAY (10), DOSES ("0 1 3"),
# STEPS (850), PERIOD (0.85), REGION, EXTRA (para las dos etapas) y
# MODEL (opciones del modelo de especies, p. ej. "beta=0.7 i_iia=0").
set -uo pipefail
PREFIX=${PREFIX:-$HOME/gpu}
[ -f "$PREFIX/env.sh" ] && source "$PREFIX/env.sh"
export LC_ALL=C

DIR=${DIR:-$HOME/runs/fsi}
MESH=${MESH:-$PREFIX/meshes/Coarse.mesh}
WALL=${WALL:-$PREFIX/meshes/AtriumShell_Wedges_1mm.mesh}
BIN=${BIN:-$PREFIX/rodin/build-cuda/examples/Kokkos/Heart/KokkosAtriumThrombosisPETSc}
CYCLES=${CYCLES:-3}
RECORD=${RECORD:-2}
P_IN=${P_IN:-900}
FSI_TOL=${FSI_TOL:-1e-3}
FSI_ITER=${FSI_ITER:-20}
SPECIES=${SPECIES:-600}
DT=${DT:-0.1}
REPLAY=${REPLAY:-10}
DOSES=${DOSES:-"0 1 3"}
STEPS=${STEPS:-850}
PERIOD=${PERIOD:-0.85}
REGION=${REGION:-44,188.4,-197.3,13}
EXTRA=${EXTRA:-}
MODEL=${MODEL:-}
KASTRUP=4e-13

log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -x "$BIN" ] || die "no encuentro $BIN"
grep -aq "fsi_reuse" "$BIN" || die "el ejecutable no tiene el FSI: recompilar"
[ -f "$MESH" ] || die "no encuentro la malla del fluido $MESH"
[ -f "$WALL" ] || die "no encuentro la malla de la pared $WALL"
[ $((STEPS % REPLAY)) -eq 0 ] || die "replay_every ($REPLAY) tiene que dividir steps ($STEPS)"
[ "$RECORD" -le "$CYCLES" ] || die "RECORD ($RECORD) no puede superar CYCLES ($CYCLES)"
mkdir -p "$DIR" && cd "$DIR" || die "no puedo entrar en $DIR"

COMMON="steps=$STEPS period=$PERIOD p_in=$P_IN region=$REGION replay_every=$REPLAY $EXTRA"

# 1. El flujo con la pared móvil; species_time=0: sólo se graba el ciclo.
if [ ! -f fsi.done ]; then
  log "FSI: $CYCLES ciclos, se promedian los últimos $RECORD"
  "$BIN" "$MESH" output=fsi $COMMON fluid=CY order=1 assembly=fused fsi="$WALL" \
    fsi_tol=$FSI_TOL fsi_iterations=$FSI_ITER cycles=$CYCLES record_cycles=$RECORD \
    species=1 species_time=0 save_cycle=fsi.cycle output_every=$((STEPS / 20)) \
    > fsi.log 2>&1 && touch fsi.done || die "el FSI falló; ver $DIR/fsi.log"
fi
grep -E "^\[fsi\]" fsi.log | head -5 | sed 's/^/  /'
tail -1 fsi.csv | sed 's/^/  última fila: /'

# 2. Especies sobre el ciclo guardado, una corrida por dosis.
for d in $DOSES; do
  name="species_d$d"
  [ -f "$name.done" ] && { log "$name: ya está"; continue; }
  jx=$(python3 -c "print($d * $KASTRUP)")
  log "$name: $SPECIES s de sangre, j_X = $jx"
  "$BIN" "$MESH" output="$name" $COMMON cycle=fsi.cycle species=1 \
    species_time=$SPECIES species_dt=$DT j_x="$jx" species_every=100 $MODEL \
    > "$name.log" 2>&1 && touch "$name.done" || log "$name: FALLÓ"
  grep -E "^\[species\]" "$name.log" | tail -3 | sed 's/^/    /'
done
