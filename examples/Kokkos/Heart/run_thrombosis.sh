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
# FLUID (TVE; N, CY, VE): fluido de la etapa 2 y de las especies.
# DOSES ("0.3 1 3 10", en unidades de Kastrup), RHYTHMS ("SR FA"), REGION
# (la orejuela, x,y,z,r en mm), REPLAY (10), CK (170), MAXTRY (3), EXTRA.
#
# Modelo PTAGX-c v2.4 (PTAGX_final.md), con los valores por omisión del ejecutable: TAU_A
# (0.035 Pa, umbral absoluto, el mismo para RS y FA), HILL_N (2), K_TAU (30 s),
# BETA (0.7), F_XI (0; reparto del eje k_a + g(1 - eps) = 0.035), TAU_MAX
# (3600 s), TAU_SPIN (20000 s, máximo del arranque de tau_R, que se detiene al
# converger). Fármacos: I_IIA (anti-IIa total, nM; K_d = 10 nM), C_XA,
# HEP_IIA, HEP_XA, WARFARIN (todos 0).
set -uo pipefail
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
export LC_ALL=C

RUNS=${RUNS:-$HOME/runs}
DIR=${DIR:-$RUNS/thrombosis}
MESH=${MESH:-$RUNS/fa/Atrium.mesh}
BIN=${BIN:-${RODIN_BIN:-$HOME/gpu/rodin/build-cuda/examples/Kokkos/Heart}/KokkosAtriumThrombosisPETSc}
SPIN=${SPIN:-8}
CYCLES=${CYCLES:-6}
FLUID=${FLUID:-TVE}
FT=$(echo "$FLUID" | tr A-Z a-z)
SPECIES=${SPECIES:-600}
DT=${DT:-0.1}
REPLAY=${REPLAY:-10}
DOSES=${DOSES:-"0.3 1 3 10"}
RHYTHMS=${RHYTHMS:-"SR FA"}
REGION=${REGION:-44,188.4,-197.3,13}
P_IN_SR=${P_IN_SR:-1200}
P_IN_FA=${P_IN_FA:-900}
PERIOD=${PERIOD:-0.85}
STEPS=${STEPS:-850}
CK=${CK:-170}
MAXTRY=${MAXTRY:-3}
EXTRA=${EXTRA:-}
TAU_A=${TAU_A:-0.035}
HILL_N=${HILL_N:-2}
K_TAU=${K_TAU:-30}
BETA=${BETA:-0.7}
F_XI=${F_XI:-0}
TAU_MAX=${TAU_MAX:-3600}
TAU_SPIN=${TAU_SPIN:-20000}
I_IIA=${I_IIA:-0}
C_XA=${C_XA:-0}
HEP_IIA=${HEP_IIA:-0}
HEP_XA=${HEP_XA:-0}
WARFARIN=${WARFARIN:-0}
KASTRUP=4e-13

log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -x "$BIN" ] || die "no encuentro el ejecutable $BIN (compilar KokkosAtriumThrombosisPETSc)"
[ -f "$MESH" ] || die "no encuentro la malla $MESH"
mkdir -p "$DIR" && cd "$DIR" || die "no puedo entrar en $DIR"

# grep directo sobre el binario: con pipefail, "strings | grep -q" falla por
# SIGPIPE en un ejecutable grande aunque la cadena esté.
if ! grep -aq "species_time" "$BIN"; then
  die "el ejecutable es anterior a las especies: recompilar"
fi
if [ $((STEPS % REPLAY)) -ne 0 ]; then
  die "replay_every ($REPLAY) tiene que dividir steps ($STEPS)"
fi
# El ejecutable ignora en silencio una opción que no conoce: se comprueba que
# sea el de la v2.4 antes de gastar horas de GPU.
grep -aq "kd_iia" "$BIN" || die "el ejecutable es anterior a la v2.4: recompilar"

MODEL="tau_a=$TAU_A hill_n=$HILL_N k_tau=$K_TAU beta=$BETA f_xi=$F_XI"
MODEL="$MODEL tau_max=$TAU_MAX tau_spin=$TAU_SPIN c_xa=$C_XA"
MODEL="$MODEL i_iia=$(awk -v n="$I_IIA" 'BEGIN { printf "%g", n * 1e-6 }')"
MODEL="$MODEL hep_iia=$HEP_IIA hep_xa=$HEP_XA warfarin=$WARFARIN"
COMMON="steps=$STEPS period=$PERIOD checkpoint_every=$CK region=$REGION $MODEL $EXTRA"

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
  if [ ! -f "${FT}_$rhythm.done" ]; then
    cp -f "spin_$rhythm.restart" "${FT}_$rhythm.restart" 2>/dev/null
    run "${FT}_$rhythm" fluid=$FLUID cycles=$CYCLES p_in=$p species=0 output_every=$STEPS \
      || die "no convergió el TVE de $rhythm"
  fi
  grep -E "Wi_max|tr\(c\)_max" "${FT}_$rhythm.log" | tail -1 | sed "s/^/[$rhythm] /"
done

# 3. Especies: un ciclo de TVE (que se graba) más SPECIES segundos de sangre.
for rhythm in $RHYTHMS; do
  p=$(pressure "$rhythm")
  for d in $DOSES; do
    name="ptagx_${rhythm}_d${d}"
    [ -f "$name.done" ] && { log "$name: ya está"; continue; }
    cp -f "${FT}_$rhythm.restart" "$name.restart"
    jx=$(python3 -c "print($d * $KASTRUP)")
    # checkpoint_every enorme: la etapa de especies no se reinicia, y un punto
    # de reinicio a mitad del ciclo grabado no serviría de nada.
    "$BIN" "$MESH" output="$name" $COMMON fluid=$FLUID cycles=1 p_in=$p \
      restart="$name.restart" species=1 species_time=$SPECIES species_dt=$DT \
      replay_every=$REPLAY j_x="$jx" \
      checkpoint_every=$((STEPS * 1000)) output_every=$STEPS species_every=100 \
      > "$name.log" 2>&1 && touch "$name.done" || log "$name: FALLÓ"
    grep -E "^\[species\]" "$name.log" | tail -5 | sed 's/^/    /'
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
