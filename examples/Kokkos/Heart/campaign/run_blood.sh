#!/bin/bash
# Campaña "sangre de referencia" del atrio en GPU: los mismos latidos con
#   N     newtoniano, mu = eta_inf del conjunto
#   CY    Carreau-Yasuda de sangre a 37 °C (Boyd, Buick & Green 2007)
#   VE    Owens con la estructura en equilibrio (misma viscosidad que CY)
#   TVE   Owens con la cinética de los agregados
#   GNPt  newtoniano generalizado con la viscosidad estacionaria de PTTt
#   PTTt  tres modos PTT lineal ajustados (blood_models.py --fit-modes) a la
#         viscosidad de CY y a la viscoelasticidad oscilatoria de Thurston
#         (eta', eta'' a 2 Hz); tiempos de relajación 7 s, 47 ms y 5 ms
# y, si se piden en FLUIDS, GNP y PTT: los cuatro modos de sangre entera de
# Campo-Deaño et al. (2013), tal como se publicaron.
# VE/CY y PTTt/GNPt aíslan la memoria elástica con dos familias constitutivas
# distintas (Owens sobrestima la elasticidad de Thurston a 1 1/s, PTTt la
# reproduce dentro de ~25 %); TVE/VE, la tixotropía; CY/N y GNPt/N, el
# adelgazamiento.
#
# Pasos (se puede relanzar: salta lo hecho y retoma un bloque cortado):
#   0. driver al día (recompila si hace falta) y sus dos verificaciones:
#      cizalle simple estacionario contra la solución cerrada y transporte de
#      una gaussiana (verify_*.log);
#   1. blood_models.py: reometría de los modelos contra Thurston (blood_models.txt);
#   2. arranque: N del conjunto durante SPIN ciclos, desde START si existe
#      (flujo ya desarrollado) o desde el reposo;
#   3. elección del solver lineal (SOLVER=auto): 170 pasos con Jacobi y con
#      Schur + multimalla, se queda con el más rápido;
#   4. rondas de BLOCK ciclos por fluido, todos desde el mismo arranque, con
#      transporte corregido (TRANSPORT=2), init=steady y trazadores; tras cada
#      ronda blood_stats.py da los efectos pareados con su IC 95 %. Se detiene
#      cuando, con al menos MIN ciclos útiles, la estasis y el ECAP de la
#      orejuela de todos los pares quedan dentro de ±TARGET o son
#      significativos, o al llegar a MAX ciclos. Un archivo STOP en DIR lo
#      detiene al final del bloque en curso.
#
# Variables: DIR ($HOME/runs/blood), SRC ($HOME/runs/fa: malla y arranque),
# FLUIDS ("N CY VE TVE"; admite GNP y PTT), BLOOD (ref), SPIN (6), BLOCK (4), MIN (12),
# MAX (24), SKIP (4), TARGET (0.05), TRANSPORT (2), OUT_EVERY (50), CK (170),
# REGION (orejuela, mm), EXTRA ("p_in=900"), SOLVER (auto; jacobi; schur),
# LAG (5), LAMBDA_H (0.005), KILL (0: espera a la GPU; 1: detiene lo que corra),
# MODES_T (modos de PTTt, "eta:lambda:epsilon" con comas),
# CASES: casos "nombre:fluido:clave=valor+clave=valor[:referencia]"; cada uno
# se compara con su referencia (por defecto, su fluido base). Por defecto GNPt
# y PTTt; MORE añade otros con la misma forma, por ejemplo la sensibilidad de
# TVE al transporte, a la cinética y a la elasticidad:
#   MORE="TVE1:TVE:transport=1 TVEl:TVE:a0=0.3+a_crit=0.6 TVEr:TVE:a0=3+a_crit=6 VE15:VE:lambda_h=0.015:CY"
# PAIRS: pares A/B de la estadística (por defecto los de arriba, más cada caso
# extra contra su referencia).
set -uo pipefail
source "$HOME/gpu/env.sh"
export LC_ALL=C
RUNS=${RUNS:-$HOME/runs}
DIR=${DIR:-$RUNS/blood}
SRC=${SRC:-$RUNS/fa}
FLUIDS=${FLUIDS:-N CY VE TVE}
MODES_T=${MODES_T:-0.060,0.0063,0.0029:7,0.047,0.005:0.65,1,1}
IFS=: read -r mt_eta mt_lambda mt_eps <<< "$MODES_T"
MT="modes_eta=$mt_eta+modes_lambda=$mt_lambda+modes_epsilon=$mt_eps"
CASES=${CASES-GNPt:GNP:$MT:N PTTt:PTT:$MT:GNPt}
CASES="$CASES ${MORE:-}"
BLOOD=${BLOOD:-ref}
SPIN=${SPIN:-6}
BLOCK=${BLOCK:-4}
MIN=${MIN:-12}
MAX=${MAX:-24}
SKIP=${SKIP:-4}
TARGET=${TARGET:-0.05}
TRANSPORT=${TRANSPORT:-2}
OUT_EVERY=${OUT_EVERY:-50}
CK=${CK:-170}
MAXTRY=${MAXTRY:-20}
KILL=${KILL:-0}
SOLVER=${SOLVER:-auto}
LAG=${LAG:-5}
LAMBDA_H=${LAMBDA_H:-0.005}
REGION=${REGION:-44,188.4,-197.3,13}
EXTRA=${EXTRA:-p_in=900}
PERIOD=${PERIOD:-0.85}
STEPS=$(echo "$EXTRA" | sed -n 's/.*steps=\([0-9]*\).*/\1/p'); STEPS=${STEPS:-850}
BIN=$RODIN_BIN/KokkosAtriumRheologyPETSc
HERE=$(cd "$(dirname "$0")" && pwd)
MESH=Atrium.mesh
mkdir -p "$DIR" && cd "$DIR" || exit 1
log() { echo "[$(date '+%d %H:%M')] $*"; }
ckstep() { od -An -t u8 -j 16 -N 8 "$1" | tr -d ' '; }
script() { if [ -f "$RUNS/$1" ]; then echo "$RUNS/$1"; else echo "$HERE/$1"; fi; }

if [ "$KILL" = 1 ]; then pkill -f run_ext.sh; pkill -f run_tracers.sh; pkill -f "Kokkos""AtriumRheology"; fi
while pgrep -f "Kokkos""AtriumRheology" > /dev/null; do log "GPU ocupada; espero"; sleep 600; done

# 0. Driver y malla.
if ! grep -aq 'cycles.csv' "$BIN"; then
  log "recompilando Rodin (el driver no tiene los modelos de esta campaña)"
  SKIP_TEST=1 bash "$HOME/install_rodin_gpu.sh" build > build_blood.log 2>&1 || { log "la compilación falló: ver $DIR/build_blood.log"; exit 1; }
  source "$HOME/gpu/env.sh"
  grep -aq 'cycles.csv' "$BIN" || { log "el driver sigue sin los modelos nuevos: ¿git pull en ~/gpu/rodin?"; exit 1; }
fi
if [ ! -f "$MESH" ]; then
  [ -f "$SRC/$MESH" ] || { log "no encuentro $SRC/$MESH (variable SRC)"; exit 1; }
  ln -s "$SRC/$MESH" "$MESH"
fi
log "driver y malla: ok; $(df -BG --output=avail . | tail -1 | tr -dc 0-9) GB libres"

if [ ! -f verify.done ]; then
  ok=1
  for f in VE PTT; do
    # shellcheck disable=SC2086
    "$BIN" "$MESH" fluid=$f blood="$BLOOD" lambda_h="$LAMBDA_H" ${MT//+/ } verify=rheology output=verify_$f > verify_rheology_$f.log 2>&1 || ok=0
    log "cizalle simple, $f: $(grep -h 'largest relative error' verify_rheology_$f.log | sed 's/.*= //')"
  done
  [ $ok = 1 ] || { log "la verificación del modelo constitutivo falló: ver verify_rheology_*.log"; exit 1; }
  "$BIN" "$MESH" fluid=TVE transport=2 verify=transport verify_steps=800 output=verify_T > verify_transport.log 2>&1
  grep -h '^\[verify\]' verify_transport.log | cut -c1-230
  touch verify.done
fi

# 1. Reometría de los modelos contra Thurston.
if [ ! -f blood_models.txt ]; then
  python3 "$(script blood_models.py)" --blood "$BLOOD" --lambda-h "$LAMBDA_H" --modes "$MODES_T" --out blood_models > blood_models.log 2>&1 \
    || python3 "$(script blood_models.py)" --blood "$BLOOD" --lambda-h "$LAMBDA_H" --modes "$MODES_T" --no-figure --out blood_models > blood_models.log 2>&1 \
    || log "blood_models.py falló: ver $DIR/blood_models.log"
  [ -f blood_models.txt ] && log "reometría: $DIR/blood_models.txt"
fi

run() {   # corrida con reintentos; retoma un bloque cortado desde su reinicio más avanzado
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
  if [ -s "$n.parts" ]; then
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

# 2. Arranque común: N del conjunto.
START=${START:-}
if [ -z "$START" ]; then
  if [ -f "$SRC/long_N.parts" ]; then START=$SRC/$(tail -1 "$SRC/long_N.parts").restart
  elif [ -f "$SRC/prod_N.parts" ]; then START=$SRC/$(tail -1 "$SRC/prod_N.parts").restart
  else START=$SRC/prod_N.restart; fi
fi
if [ -f "$START" ]; then
  run spin fluid=N blood="$BLOOD" restart="$START" cycles="$SPIN" output_every=850 region="$REGION" || exit 1
else
  log "sin arranque en $START: N desde el reposo, $((SPIN + 4)) ciclos"
  run spin fluid=N blood="$BLOOD" cycles=$((SPIN + 4)) output_every=850 region="$REGION" || exit 1
fi
SPINCK=$(tail -1 spin.parts).restart
[ -f "$SPINCK" ] || { log "no encuentro $SPINCK"; exit 1; }

# 3. Solver lineal.
if [ "$SOLVER" = auto ]; then
  if [ ! -f solver.choice ]; then
    for s in jacobi schur; do
      opt="solver=$s"; [ $s = schur ] && opt="solver=schur pc_lag=$LAG"
      # shellcheck disable=SC2086
      "$BIN" "$MESH" fluid=N blood="$BLOOD" restart="$SPINCK" cycles=1 t_end=0.17 output_every=100000 \
        checkpoint_every=100000 $opt $EXTRA output=bench_$s > bench_$s.log 2>&1 || echo "falló" > bench_$s.fail
    done
    : > solver.log
    python3 - << 'PY' > solver.choice
import csv, os
best, name = None, "jacobi"
for s in ("jacobi", "schur"):
    if os.path.exists(f"bench_{s}.fail") or not os.path.exists(f"bench_{s}.csv"):
        continue
    r = list(csv.DictReader(open(f"bench_{s}.csv")))[10:]
    if len(r) < 100:
        continue
    t = sum(float(x["solve"]) + float(x["assembly"]) for x in r) / len(r)
    it = sum(float(x["iterations"]) for x in r) / len(r)
    open("solver.log", "a").write(f"{s}: {t:.3f} s por paso (ensamble + solución), {it:.0f} iteraciones\n")
    if best is None or t < best:
        best, name = t, s
print(name)
PY
    log "solver: $(tr '\n' ';' < solver.log) elijo $(cat solver.choice)"
  fi
  SOLVER=$(cat solver.choice)
fi
SOLV="solver=$SOLVER"; [ "$SOLVER" = schur ] && SOLV="solver=schur pc_lag=$LAG"

# 4. Casos: nombre -> fluido y claves.
declare -A FL KEYS BASEOF
ORDER=()
for f in $FLUIDS; do FL[$f]=$f; KEYS[$f]=""; ORDER+=("$f"); done
for c in $CASES; do
  IFS=: read -r name fluid keys ref <<< "$c"
  FL[$name]=$fluid; KEYS[$name]=${keys//+/ }; BASEOF[$name]=${ref:-$fluid}; ORDER+=("$name")
done
if [ -z "${PAIRS:-}" ]; then
  PAIRS=""
  has() { [[ " ${ORDER[*]} " == *" $1 "* ]]; }
  for p in CY/N VE/CY TVE/VE TVE/CY GNP/N PTT/GNP; do has "${p%/*}" && has "${p#*/}" && PAIRS="$PAIRS,$p"; done
  for c in $CASES; do name=${c%%:*}; has "${BASEOF[$name]}" && PAIRS="$PAIRS,$name/${BASEOF[$name]}"; done
  PAIRS=${PAIRS#,}
fi
blocks_done() { local f=$1 b=0; while [ -f "bl_${f}_b$((b + 1)).done" ]; do b=$((b + 1)); done; echo "$b"; }
chain() { local f=$1 b=1; : > "bl_$f.parts"; while [ -f "bl_${f}_b$b.done" ]; do cat "bl_${f}_b$b.parts" >> "bl_$f.parts"; b=$((b + 1)); done; }
stats() {
  local spec="" f
  for f in "${ORDER[@]}"; do chain "$f"; [ -s "bl_$f.parts" ] && spec="$spec,$f:bl_$f"; done
  [ -n "$spec" ] || return 10
  python3 "$(script blood_stats.py)" runs="${spec#,}" pairs="$PAIRS" skip="$SKIP" target="$TARGET" \
    min="$MIN" out=blood > blood_stats.log 2>&1
}

log "casos: ${ORDER[*]}; pares: $PAIRS; solver $SOLVER; bloques de $BLOCK ciclos, entre $((MIN + SKIP)) y $MAX"
round=1
while :; do
  ran=0
  for f in "${ORDER[@]}"; do
    b=$(blocks_done "$f")
    [ $((b * BLOCK)) -ge "$MAX" ] && continue
    [ -f STOP ] && { log "STOP"; break 2; }
    if [ "$b" -eq 0 ]; then from=$SPINCK; else from=$(tail -1 "bl_${f}_b$b.parts").restart; fi
    [ -f "$from" ] || { log "no encuentro $from"; exit 1; }
    # shellcheck disable=SC2086
    run "bl_${f}_b$((b + 1))" fluid="${FL[$f]}" blood="$BLOOD" lambda_h="$LAMBDA_H" transport="$TRANSPORT" \
      init=steady tracers=1 region="$REGION" $SOLV ${KEYS[$f]} restart="$from" cycles="$BLOCK" \
      output_every="$OUT_EVERY" || exit 1
    ran=1
  done
  stats; r=$?
  log "ronda $round: $(grep -h '^Ciclos' blood_summary.txt 2> /dev/null); $(grep -h '^Estado' blood_summary.txt 2> /dev/null) -> $DIR/blood_summary.txt"
  [ $r -eq 0 ] && { log "precisión alcanzada"; break; }
  [ $r -ne 10 ] && log "blood_stats.py falló: ver $DIR/blood_stats.log"
  [ "$ran" = 0 ] && { log "todos los casos llegaron a $MAX ciclos"; break; }
  round=$((round + 1))
done
log "fin"
