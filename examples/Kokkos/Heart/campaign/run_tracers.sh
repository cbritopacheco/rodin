#!/bin/bash
# Trazadores eulerianos en GPU (tracers=1 del driver): edad de la sangre,
# esfuerzo acumulado y esfuerzo máximo a lo largo de la trayectoria, en la
# malla FA, para N, CY, VE y TVE. Cada fluido sigue desde el final de su
# corrida más larga (prod_* o la cadena de run_ext.sh) con los trazadores en
# cero, en bloques de BLOCK ciclos, por turnos, hasta que la edad media en la
# orejuela (REGION) llega a un régimen periódico: el cambio de su media por
# ciclo bajo TOL en dos ciclos seguidos, con al menos MIN ciclos y a lo más MAX.
# Así converge también la estructura de TVE en la orejuela. Al final (y tras
# cada ronda) tracer_summary.py compara los últimos ciclos.
# Se puede relanzar: salta lo hecho y retoma un bloque cortado.
# Variables: DIR ($HOME/runs/fa), FLUIDS ("N CY VE TVE"), BLOCK (5), MIN (10),
# MAX (30), TOL (0.02), OUT_EVERY (85), REGION (orejuela, mm), EXTRA ("p_in=900"),
# KILL (0: espera a que la GPU se libere; 1: detiene lo que corra).
set -uo pipefail
source "$HOME/gpu/env.sh"
export LC_ALL=C
RUNS=${RUNS:-$HOME/runs}
DIR=${DIR:-$RUNS/fa}
FLUIDS=${FLUIDS:-N CY VE TVE}
BLOCK=${BLOCK:-5}
MIN=${MIN:-10}
MAX=${MAX:-30}
TOL=${TOL:-0.02}
OUT_EVERY=${OUT_EVERY:-85}
CK=${CK:-170}
MAXTRY=${MAXTRY:-20}
KILL=${KILL:-0}
REGION=${REGION:-44,188.4,-197.3,13}
EXTRA=${EXTRA:-p_in=900}
PERIOD=${PERIOD:-0.85}
STEPS=$(echo "$EXTRA" | sed -n 's/.*steps=\([0-9]*\).*/\1/p'); STEPS=${STEPS:-850}
BIN=$RODIN_BIN/KokkosAtriumRheologyPETSc
MESH=Atrium.mesh
declare -A BASE=([N]=prod_N [CY]=prod_CY [VE]=prod_VE [TVE]=prod_TVE)
cd "$DIR" || exit 1
log() { echo "[$(date '+%d %H:%M')] $*"; }
ckstep() { od -An -t u8 -j 16 -N 8 "$1" | tr -d ' '; }

if [ "$KILL" = 1 ]; then pkill -f run_ext.sh; pkill -f "Kokkos""AtriumRheology"; fi
while pgrep -f "Kokkos""AtriumRheology" > /dev/null; do log "GPU ocupada; espero"; sleep 600; done
if ! grep -aq 'neighbours off the wall' "$BIN"; then
  log "recompilando Rodin (el driver no tiene los trazadores actuales)"
  SKIP_TEST=1 bash "$HOME/install_rodin_gpu.sh" build > build_tracers.log 2>&1 || { log "la compilación falló: ver $DIR/build_tracers.log"; exit 1; }
  source "$HOME/gpu/env.sh"
  grep -aq 'neighbours off the wall' "$BIN" || { log "el driver sigue sin los trazadores actuales: ¿git pull en ~/gpu/rodin?"; exit 1; }
fi
[ -f "$MESH" ] || { log "no encuentro $DIR/$MESH"; exit 1; }
EXTRA="$EXTRA tracers=1 region=$REGION"

run() {   # como en run_fa.sh, pero retoma un bloque cortado
  local n=$1; shift
  [ -f "$n.done" ] && return 0
  local base=() cycles=0 from="" at=0 a
  for a in "$@"; do
    case $a in
      cycles=*) cycles=${a#cycles=} ;;
      restart=*) from=${a#restart=}; at=$(ckstep "$from") ;;
      *) base+=("$a") ;;
    esac
  done
  local end=$((at + cycles * STEPS)) part=$n try=0 limit=("cycles=$cycles") q
  if [ -s "$n.parts" ]; then   # bloque cortado: sigue desde el reinicio más avanzado
    for q in $(tac "$n.parts"); do
      if [ -f "$q.restart" ] && [ "$(ckstep "$q.restart")" -gt "$at" ]; then
        from=$q.restart; at=$(ckstep "$from"); break
      fi
    done
    [ "$at" -lt "$end" ] || { touch "$n.done"; return 0; }
    limit=("cycles=$(((end - at + STEPS - 1) / STEPS))" "t_end=$(awk -v r="$((end - at))" -v p="$PERIOD" -v s="$STEPS" 'BEGIN {printf "%.9f", r * p / s}')")
    part=${n}_r$(wc -l < "$n.parts")
    echo "$part" >> "$n.parts"
    log "$n: retomo desde el paso $at ($from)"
  else
    echo "$n" > "$n.parts"
  fi
  while :; do
    log "$part (pasos $((at + 1))-$end)"
    # shellcheck disable=SC2086
    if "$BIN" "$MESH" "${base[@]}" ${from:+restart=$from} "${limit[@]}" checkpoint_every="$CK" \
         $EXTRA output="$part" > "$part.log" 2>&1; then
      touch "$n.done"
      grep -E '^Rheology' "$part.log" | tail -1 | cut -c1-160
      return 0
    fi
    log "$part FALLÓ: $(grep -m1 -E 'Diverged|did not converge|PETSC ERROR: [A-Z]|what\(\)' "$part.log" | cut -c1-150)"
    try=$((try + 1))
    [ "$try" -le "$MAXTRY" ] || { log "$n: sin más reintentos"; return 1; }
    if [ -f "$part.restart" ]; then from=$part.restart; at=$(ckstep "$from"); fi
    local rem=$((end - at))
    [ "$rem" -gt 0 ] || { touch "$n.done"; return 0; }
    limit=("cycles=$(((rem + STEPS - 1) / STEPS))" "t_end=$(awk -v r="$rem" -v p="$PERIOD" -v s="$STEPS" 'BEGIN {printf "%.9f", r * p / s}')")
    part=${n}_r$(wc -l < "$n.parts")
    echo "$part" >> "$n.parts"
    sleep 30
  done
}

parts_of() { if [ -f "$1.parts" ]; then cat "$1.parts"; else echo "$1"; fi; }
start_of() {   # punto de reinicio del que parten los trazadores de un fluido
  local f=$1
  if [ -f "long_$f.parts" ]; then tail -1 "long_$f.parts"; else parts_of "${BASE[$f]}" | tail -1; fi
}
blocks_done() { local f=$1 b=0; while [ -f "trc_${f}_b$((b + 1)).done" ]; do b=$((b + 1)); done; echo "$b"; }
chain() {      # trc_<f>.parts: los bloques terminados, en orden
  local f=$1 b=1
  : > "trc_$f.parts"
  while [ -f "trc_${f}_b$b.done" ]; do cat "trc_${f}_b$b.parts" >> "trc_$f.parts"; b=$((b + 1)); done
}
converged() {  # 0 si la edad media de la orejuela ya es periódica
  python3 - "$1" "$TOL" "$MIN" << 'PY'
import csv, sys
import numpy as np
p, tol, nmin = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
byt = {}
for q in open(p + ".parts").read().split():
    for r in csv.DictReader(open(q + ".csv")):
        byt[round(float(r["t"]), 9)] = r
rows = [byt[t] for t in sorted(byt)]
cyc = np.array([int(float(r["cycle"])) for r in rows])
age = np.array([float(r["regionMeanAge"]) for r in rows])
cs = sorted(set(cyc))
full = [c for c in cs if np.sum(cyc == c) == max(np.sum(cyc == k) for k in cs)]
m = [age[cyc == c].mean() for c in full]
ch = [abs(m[i] / m[i - 1] - 1) for i in range(1, len(m))]
print(f"{p}: {len(m)} ciclos; edad media en la región por ciclo (s): "
      + " ".join(f"{x:.2f}" for x in m[-4:]) + (f"; cambio {100 * ch[-1]:.1f}%" if ch else ""))
sys.exit(0 if len(m) >= nmin and len(ch) >= 2 and max(ch[-2:]) < tol else 1)
PY
}

round=1
while :; do
  pending=0
  for f in $FLUIDS; do
    [ -n "${BASE[$f]:-}" ] || { log "no conozco el fluido $f"; exit 1; }
    chain "$f"
    b=$(blocks_done "$f")
    if [ "$b" -gt 0 ] && converged "trc_$f"; then log "$f: edad periódica en la orejuela"; continue; fi
    if [ $((b * BLOCK)) -ge "$MAX" ]; then log "$f: $MAX ciclos sin llegar a TOL = $TOL"; continue; fi
    [ -f STOP ] && { log "STOP"; break 2; }
    pending=1
    if [ "$b" -eq 0 ]; then from=$(start_of "$f").restart; else from=$(tail -1 "trc_${f}_b$b.parts").restart; fi
    [ -f "$from" ] || { log "no encuentro $from"; exit 1; }
    # shellcheck disable=SC2086
    run "trc_${f}_b$((b + 1))" fluid="$f" restart="$from" cycles="$BLOCK" output_every="$OUT_EVERY" || exit 1
    chain "$f"
  done
  spec=""
  for f in $FLUIDS; do [ -s "trc_$f.parts" ] && spec="$spec,$f:trc_$f"; done
  [ -n "$spec" ] && python3 "$RUNS/tracer_summary.py" runs="${spec#,}" out=tracers > tracers.log 2>&1 \
    && log "resumen: $DIR/tracers_summary.txt (ronda $round)"
  [ "$pending" = 0 ] && break
  round=$((round + 1))
done
log "fin"
