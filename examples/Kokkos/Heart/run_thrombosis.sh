#!/bin/bash
# Coagulación (PTAGX-c) sobre el flujo TVE del atrio, en GPU.
#
# La idea que hace barato esto: el flujo cuesta un sistema lineal por paso de
# 1 ms y las especies necesitan minutos de sangre, así que el flujo se resuelve
# una vez por ritmo, se guarda un ciclo, y las especies lo repiten. Un barrido
# de dosis sólo repite el ciclo guardado, no la puesta en régimen.
#
# Pasos:
#   1. arranque newtoniano SPIN ciclos (sólo si no hay punto de reinicio);
#   2. TVE CYCLES ciclos desde ahí, hasta que n y psi sean periódicos;
#   3. por cada ritmo y cada dosis: un ciclo de TVE más SPECIES segundos de
#      sangre con paso DT (ver SPECIES en la cabecera del .cpp);
#   4. tabla comparada con thrombosis_summary.py.
#
# Ritmos: RS carga venosa P_IN_SR, FA P_IN_FA (menos llenado). Ojo: el dominio
# es fijo, así que ninguno de los dos tiene onda A y el contraste entre ritmos
# es sólo el de la carga. Es un piso, no un techo, del contraste real.
#
# Se puede relanzar: salta lo que ya esté hecho. Cada corrida se retoma sola
# desde su último punto de reinicio hasta MAXTRY veces.
#
# Variables: DIR, MESH, SPIN (8), CYCLES (6), SPECIES (600 s), DT (0.1 s),
# DOSES ("0.3 1 3 10", en unidades de Kastrup; con la película, en estasis
# (delta_c = 68 um) 1x enciende en ~170 s y en cizalle moderado (40 um) hace
# falta 10x: el barrido de antes, hasta 30x, encendía todo), RHYTHMS ("SR FA"), REGION
# (la orejuela, x,y,z,r en mm), TAU_REL (0.5), REPLAY (10), CK (170), MAXTRY (3).
# Pared: por omisión película (film=1, film_xi=5e-3 m) y activación de Hill
# (e_law=hill, hill_n=3) con umbral TAU_REL x la mediana del TAWSS del cuerpo
# (tau_ref=median). Lo anterior: EXTRA="film=0 e_law=sigmoid tau_ref=mean".
set -uo pipefail
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
export LC_ALL=C

RUNS=${RUNS:-$HOME/runs}
DIR=${DIR:-$RUNS/thrombosis}
MESH=${MESH:-$RUNS/fa/Atrium.mesh}
BIN=${BIN:-${RODIN_BIN:-$HOME/gpu/rodin/build-cuda/examples/Kokkos/Heart}/KokkosAtriumThrombosisPETSc}
SPIN=${SPIN:-8}
CYCLES=${CYCLES:-6}
SPECIES=${SPECIES:-600}
DT=${DT:-0.1}
REPLAY=${REPLAY:-10}
DOSES=${DOSES:-"0.3 1 3 10"}
RHYTHMS=${RHYTHMS:-"SR FA"}
REGION=${REGION:-44,188.4,-197.3,13}
TAU_REL=${TAU_REL:-0.5}
P_IN_SR=${P_IN_SR:-1200}
P_IN_FA=${P_IN_FA:-900}
PERIOD=${PERIOD:-0.85}
STEPS=${STEPS:-850}
CK=${CK:-170}
MAXTRY=${MAXTRY:-3}
EXTRA=${EXTRA:-}
KASTRUP=4e-13

log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -x "$BIN" ] || die "no encuentro el ejecutable $BIN (compilar KokkosAtriumThrombosisPETSc)"
[ -f "$MESH" ] || die "no encuentro la malla $MESH"
"$BIN" --help 2>&1 | head -0
mkdir -p "$DIR" && cd "$DIR" || die "no puedo entrar en $DIR"

if ! strings "$BIN" | grep -q "species_time"; then
  die "el ejecutable es anterior a las especies: recompilar"
fi
if [ $((STEPS % REPLAY)) -ne 0 ]; then
  die "replay_every ($REPLAY) tiene que dividir steps ($STEPS)"
fi

COMMON="steps=$STEPS period=$PERIOD checkpoint_every=$CK region=$REGION $EXTRA"

# Una corrida, con reintentos desde su propio punto de reinicio.
run() {
  local name=$1; shift
  if [ -f "$name.done" ]; then log "$name: ya está"; return 0; fi
  local try=0 restart=""
  while [ $try -lt "$MAXTRY" ]; do
    [ -f "$name.restart" ] && restart="restart=$name.restart"
    log "$name: $* $restart"
    if "$BIN" "$MESH" output="$name" $COMMON "$@" $restart > "$name.log" 2>&1; then
      touch "$name.done"; return 0
    fi
    try=$((try + 1))
    log "$name: cayó (intento $try/$MAXTRY); últimas líneas:"
    tail -3 "$name.log" | sed 's/^/    /'
    [ -f "$name.restart" ] || break
  done
  log "$name: FALLÓ"
  return 1
}

pressure() { [ "$1" = "FA" ] && echo "$P_IN_FA" || echo "$P_IN_SR"; }

# 1-2. Flujo desarrollado por ritmo: arranque newtoniano y luego TVE.
for rhythm in $RHYTHMS; do
  p=$(pressure "$rhythm")
  if [ ! -f "spin_$rhythm.done" ]; then
    run "spin_$rhythm" fluid=N cycles=$SPIN p_in=$p species=0 output_every=$STEPS \
      || die "no arrancó el flujo de $rhythm"
  fi
  if [ ! -f "tve_$rhythm.done" ]; then
    cp -f "spin_$rhythm.restart" "tve_$rhythm.restart" 2>/dev/null
    run "tve_$rhythm" fluid=TVE cycles=$CYCLES p_in=$p species=0 output_every=$STEPS \
      || die "no convergió el TVE de $rhythm"
  fi
  grep -E "Wi_max|tr\(c\)_max" "tve_$rhythm.log" | tail -1 | sed "s/^/[$rhythm] /"
done

# 3. Especies: un ciclo de TVE (que se graba) más SPECIES segundos de sangre.
for rhythm in $RHYTHMS; do
  p=$(pressure "$rhythm")
  for d in $DOSES; do
    name="ptagx_${rhythm}_d${d}"
    [ -f "$name.done" ] && { log "$name: ya está"; continue; }
    cp -f "tve_$rhythm.restart" "$name.restart"
    jx=$(python3 -c "print($d * $KASTRUP)")
    # checkpoint_every enorme: la etapa de especies no se reinicia, y un punto
    # de reinicio a mitad del ciclo grabado no serviría de nada.
    "$BIN" "$MESH" output="$name" $COMMON fluid=TVE cycles=1 p_in=$p \
      restart="$name.restart" species=1 species_time=$SPECIES species_dt=$DT \
      replay_every=$REPLAY j_x="$jx" tau_a_rel=$TAU_REL \
      checkpoint_every=$((STEPS * 1000)) output_every=$STEPS species_every=100 \
      > "$name.log" 2>&1 && touch "$name.done" || log "$name: FALLÓ"
    grep -E "^\[species\]" "$name.log" | tail -4 | sed 's/^/    /'
  done
done

# 4. Tabla.
SUM=$(dirname "$0")/thrombosis_summary.py
if [ -f "$SUM" ]; then
  python3 "$SUM" --dir "$DIR" --doses "$DOSES" --rhythms "$RHYTHMS" | tee summary.md
else
  log "no encuentro thrombosis_summary.py; las columnas están en *_species.csv"
fi
log "listo. Campos en $DIR/ptagx_*.xdmf (ParaView), series en *_species.csv"
