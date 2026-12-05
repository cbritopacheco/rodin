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
# DOSES ("0.3 1 3 10", en unidades de Kastrup; con la película, en estasis
# (delta_c = 68 um) 1x enciende en ~170 s y en cizalle moderado (40 um) hace
# falta 10x: el barrido de antes, hasta 30x, encendía todo), RHYTHMS ("SR FA"), REGION
# (la orejuela, x,y,z,r en mm), TAU_REL (0.5), REPLAY (10), CK (170), MAXTRY (3).
# Pared: por omisión película (film=1, film_xi=5e-3 m) y activación de Hill
# (e_law=hill, HILL_N=3; la v2.2 pide 2) con umbral TAU_REL x la mediana
# del TAWSS del cuerpo (tau_ref=median). Para lo anterior:
# EXTRA="film=0 e_law=sigmoid tau_ref=mean".
#
# La v2.2 completa es: V21=1 BETA=0.7 HILL_N=2 RESIDENCE=1 K_TAU=<K_tau>.
#
# Modelo: V21 (0) cambia la trombomodulina de sumidero lineal a la partición
# saturable chi(T_w) de la ec. (21) y enciende el freno de proteína C; con
# V21=0 la cinética es la de la versión 1 bit a bit. BETA (1) es el piso basal
# de trombomodulina de la v2.2, f_TM = 1 - BETA*E: con BETA=1 no hay piso y la
# orejuela queda sin protección donde E=1, que es lo que la v2.2 corrige;
# usa 0.6-0.8. F_XI (-1, apagado) reparte el 0.035 entre k_a y la vía del Xa
# sobre el eje k_a + g(1-eps). Fármacos: C_IIA, C_XA, HEP_IIA, HEP_XA,
# WARFARIN (todos 0).
#
# Tiempo de residencia: RESIDENCE=1 transporta tau_R y lo escribe al XDMF sin
# tocar la dinámica, que es la forma de filtrar el mapa de riesgo sin cambiar
# nada. K_TAU>0 además multiplica la activación por tau_R/(K_TAU + tau_R), de
# modo que un parche de pared necesita cizalle bajo Y sangre vieja. TAU_MAX
# (600 s) es el tope del campo. TAU_SPIN (2400 s de sangre) es el máximo del
# arranque de tau_R, que se detiene antes al converger; el log dice si
# convergió, y un valor que no convergió todavía carga su condición inicial.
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
TAU_REL=${TAU_REL:-0.5}
P_IN_SR=${P_IN_SR:-1200}
P_IN_FA=${P_IN_FA:-900}
PERIOD=${PERIOD:-0.85}
STEPS=${STEPS:-850}
CK=${CK:-170}
MAXTRY=${MAXTRY:-3}
EXTRA=${EXTRA:-}
V21=${V21:-0}
BETA=${BETA:-1}
HILL_N=${HILL_N:-3}
F_XI=${F_XI:--1}
RESIDENCE=${RESIDENCE:-0}
K_TAU=${K_TAU:--1}
TAU_MAX=${TAU_MAX:-600}
TAU_SPIN=${TAU_SPIN:-2400}
C_IIA=${C_IIA:-0}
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
# El binario anterior ignoraba en silencio una opción que no conoce, así que
# aquí se comprueba antes de gastar horas de GPU en una corrida sin el módulo.
if [ "$V21" != "0" ] && ! grep -aq "k_tm_half" "$BIN"; then
  die "el ejecutable no trae la versión 2.1: recompilar"
fi
if [ "$RESIDENCE" != "0" ] || [ "$(python3 -c "print(1 if float('$K_TAU') > 0 else 0)")" = "1" ]; then
  grep -aq "tau_spin" "$BIN" || die "el ejecutable no trae tau_R: recompilar"
fi

MODEL="v21=$V21 beta=$BETA f_xi=$F_XI hill_n=$HILL_N c_iia=$C_IIA c_xa=$C_XA"
MODEL="$MODEL hep_iia=$HEP_IIA hep_xa=$HEP_XA"
MODEL="$MODEL warfarin=$WARFARIN residence=$RESIDENCE k_tau=$K_TAU"
MODEL="$MODEL tau_max=$TAU_MAX tau_spin=$TAU_SPIN"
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
      replay_every=$REPLAY j_x="$jx" tau_a_rel=$TAU_REL \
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
