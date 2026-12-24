#!/bin/bash
# Un ciclo más de TVE con salida densa para los videos (atrium_cinema.py, atrium_movie.py).
# Si existe la corrida con trazadores (trc_TVE, de run_tracers.sh), parte de su
# final con tracers=1: la edad de la sangre llega ya desarrollada y sale en el
# video (movie_TVE_trc). Si no, parte del final de prod_TVE (movie_TVE).
# Escribe cada EVERY pasos: 171 cuadros por ciclo, ~10 GB, ~40 min en la 5090.
# Espera a que terminen run_fa.sh, run_ext.sh y run_tracers.sh para no compartir la GPU.
# Variables: DIR ($HOME/runs/fa), EVERY (5), EXTRA ("p_in=900"), RUN (automático),
# REGION (orejuela, mm).
set -uo pipefail
source "$HOME/gpu/env.sh"
DIR=${DIR:-$HOME/runs/fa}
EVERY=${EVERY:-5}
EXTRA=${EXTRA:-p_in=900}
REGION=${REGION:-44,188.4,-197.3,13}
BIN=$RODIN_BIN/KokkosAtriumRheologyPETSc
cd "$DIR" || exit 1
log() { echo "[$(date '+%d %H:%M')] $*"; }

while pgrep -f run_fa.sh > /dev/null || pgrep -f run_ext.sh > /dev/null || pgrep -f run_tracers.sh > /dev/null \
      || pgrep -f "$BIN" > /dev/null; do
  log "la GPU está ocupada; espero"
  sleep 600
done
if [ -z "${RUN:-}" ]; then
  if [ -s trc_TVE.parts ]; then RUN=trc_TVE; else RUN=prod_TVE; fi
fi
if [ "$RUN" = trc_TVE ]; then
  OUT=movie_TVE_trc
  TRC="tracers=1 region=$REGION"
else
  OUT=movie_TVE
  TRC=""
fi
FROM=$(tail -1 "$RUN.parts").restart
[ -f "$FROM" ] || { log "no encuentro $FROM"; exit 1; }
log "$OUT desde $FROM, salida cada $EVERY pasos"
# shellcheck disable=SC2086
if "$BIN" Atrium.mesh fluid=TVE $EXTRA $TRC restart="$FROM" cycles=1 output_every="$EVERY" \
     output="$OUT" > "$OUT.log" 2>&1; then
  log "listo: $(ls "$OUT".velocity.*.h5 | wc -l) cuadros; ahora atrium_cinema.py"
else
  log "falló: $(grep -m1 -E 'PETSC ERROR|what\(\)|did not converge' "$OUT.log")"
  exit 1
fi
