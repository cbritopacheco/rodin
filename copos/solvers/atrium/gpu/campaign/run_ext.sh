#!/bin/bash
# Extiende corridas ya hechas de la campaña FA para confirmar (o descartar) el
# efecto de la elasticidad en la variabilidad entre latidos. Cada corrida sigue
# desde su último punto de reinicio (mismo estado, misma carga, misma malla), en
# bloques de BLOCK ciclos. Tras cada bloque, stats_models.py con todos los ciclos
# (la corrida original y sus extensiones se leen como una sola) y una regla de
# parada con el error jackknife de I:
#   confirmado: en todos los pares, n_req <= n (el efecto ya es significativo);
#   descartado: en todos los pares, n_req > NMAX (haría falta demasiado);
#   si no, otro bloque, hasta TOTAL ciclos usados en la estadística.
# Se puede relanzar: salta los bloques hechos y retoma un bloque cortado (apagón,
# reinicio, kill) desde su último punto de reinicio (cada CK pasos). Para
# detenerlo tras el bloque en curso: touch $DIR/STOP.
# Variables: DIR ($HOME/runs/fa), FLUIDS ("CY VE VEd"), BLOCK (4), TOTAL (16),
# NMAX (40), SKIP (2), PAIRS (cada fluido contra CY), REGION (orejuela),
# EXTRA ("p_in=900"), KILL (0: espera a que la GPU se libere; 1: detiene lo que corra).
# Etiquetas: N, CY, VE, TVE (prod_*) y VEd, TVEd (ctl_*_devss05, DEVSS 0,5).
set -uo pipefail
source "$HOME/gpu/env.sh"
export LC_ALL=C
RUNS=${RUNS:-$HOME/runs}
DIR=${DIR:-$RUNS/fa}
FLUIDS=${FLUIDS:-CY VE VEd}
BLOCK=${BLOCK:-4}
TOTAL=${TOTAL:-16}
NMAX=${NMAX:-40}
SKIP=${SKIP:-2}
CK=${CK:-170}
MAXTRY=${MAXTRY:-20}
KILL=${KILL:-0}
REGION=${REGION:-44,188.4,-197.3,13}
EXTRA=${EXTRA:-p_in=900}
PERIOD=${PERIOD:-0.85}
STEPS=$(echo "$EXTRA" | sed -n 's/.*steps=\([0-9]*\).*/\1/p'); STEPS=${STEPS:-850}
BIN=$RODIN_BIN/KokkosAtriumRheologyPETSc
MESH=Atrium.mesh
declare -A BASE=([N]=prod_N [CY]=prod_CY [VE]=prod_VE [TVE]=prod_TVE
                 [VEd]=ctl_VE_devss05 [TVEd]=ctl_TVE_devss05)
declare -A ARGS=([N]="fluid=N" [CY]="fluid=CY" [VE]="fluid=VE" [TVE]="fluid=TVE"
                 [VEd]="fluid=VE devss=0.5" [TVEd]="fluid=TVE devss=0.5")
cd "$DIR" || exit 1
log() { echo "[$(date '+%d %H:%M')] $*"; }
ckstep() { od -An -t u8 -j 16 -N 8 "$1" | tr -d ' '; }

for f in $FLUIDS; do
  [ -n "${BASE[$f]:-}" ] || { log "no conozco el fluido $f"; exit 1; }
  [ -f "${BASE[$f]}.done" ] || { log "${BASE[$f]} no terminó"; exit 1; }
done
[ -f "$MESH" ] || { log "no encuentro $DIR/$MESH"; exit 1; }
if [ -z "${PAIRS:-}" ]; then
  PAIRS=""
  for f in $FLUIDS; do [ "$f" != CY ] && PAIRS="$PAIRS,$f/CY"; done
  PAIRS=${PAIRS#,}
fi
[ -n "$PAIRS" ] || { log "no hay pares que comparar"; exit 1; }

if [ "$KILL" = 1 ]; then
  pkill -f make_movie_data.sh; pkill -f "Kokkos""AtriumRheology"
fi
while pgrep -f "Kokkos""AtriumRheology" > /dev/null; do log "GPU ocupada; espero"; sleep 600; done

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
chain() {   # long_<f>.parts: la corrida original y los bloques terminados, en orden
  local f=$1 b=1
  { parts_of "${BASE[$f]}"; while [ -f "ext_${f}_b$b.done" ]; do cat "ext_${f}_b$b.parts"; b=$((b + 1)); done; } > "long_$f.parts"
}
stats() {   # $1: nombre de salida
  local spec="" f
  for f in $FLUIDS; do chain "$f"; spec="$spec,$f:long_$f"; done
  python3 "$RUNS/stats_models.py" runs="${spec#,}" pairs="$PAIRS" skip="$SKIP" region="$REGION" \
    out="$1" > "$1.log" 2>&1 || { log "stats_models falló: ver $DIR/$1.log"; return 1; }
  grep -E "^ +[^ ]+/[^ ]+ +(atrio|región) +I:" "$1_summary.txt"
}
decide() {  # 0: seguir; 1: confirmado; 2: descartado (solo I en todo el atrio; el csv viene con \r\n)
  awk -F, -v nmax="$NMAX" 'NR > 1 && $2 == "atrio" && $3 == "I" {k++; if ($8 + 0 <= $4 + 0) c++; if ($8 + 0 > nmax + 0) d++}
       END {if (k && c == k) exit 1; if (k && d == k) exit 2; exit 0}' "$1_jack.csv"
}

# Punto de partida: lo que ya hay.
stats ext_b0 || exit 1
used=$(sed -n 's/.*(n = \([0-9]*\)).*/\1/p' ext_b0_summary.txt | head -1)
log "ciclos usados hoy: $used; objetivo $TOTAL; bloques de $BLOCK; $(df -BG --output=avail . | tail -1 | tr -dc 0-9) GB libres"
b=1
while [ "$used" -lt "$TOTAL" ]; do
  decide ext_b$((b - 1)); r=$?
  [ $r -eq 1 ] && { log "confirmado con n = $used: n_req <= n en todos los pares"; break; }
  [ $r -eq 2 ] && { log "descartado con n = $used: n_req > $NMAX en todos los pares"; break; }
  [ -f STOP ] && { log "STOP"; break; }
  for f in $FLUIDS; do
    if [ ! -f "ext_${f}_b$b.done" ]; then
      chain "$f"
      from=$(tail -1 "long_$f.parts").restart
      [ -f "$from" ] || { log "no encuentro $from"; exit 1; }
      [ $(( $(ckstep "$from") % STEPS )) -eq 0 ] || { log "$from no está al final de un ciclo"; exit 1; }
      # shellcheck disable=SC2086
      run "ext_${f}_b$b" ${ARGS[$f]} restart="$from" cycles="$BLOCK" output_every=50 || exit 1
    fi
  done
  stats ext_b$b || exit 1
  used=$(sed -n 's/.*(n = \([0-9]*\)).*/\1/p' ext_b${b}_summary.txt | head -1)
  b=$((b + 1))
done
log "fin: $DIR/ext_b$((b - 1))_summary.txt"
