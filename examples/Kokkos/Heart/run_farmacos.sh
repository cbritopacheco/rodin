#!/bin/bash
# Tres fármacos a una misma dosis crítica de factor tisular, flujo Carreau-Yasuda.
#
# Una sola carga j_X (DOSE, en unidades de Kastrup: la crítica, la que apenas
# enciende sin fármaco) y cuatro corridas de especies sobre el MISMO ciclo
# guardado: sin fármaco, anti-Xa, anti-IIa y warfarina. Así la única diferencia
# entre ellas es el fármaco.
#
# Pasos (se puede relanzar: salta lo hecho):
#   1. flujo por ritmo: arranque newtoniano SPIN ciclos y CY CYCLES ciclos;
#      si DIR ya tiene spin_<ritmo> y cy_<ritmo> de run_fa_fine.sh o de
#      run_thrombosis.sh con FLUID=CY, los reusa. Por omisión DIR y MESH son
#      los de run_fa_fine.sh: la dosis crítica sólo vale en la malla en que
#      se encontró;
#   2. por ritmo y fármaco: un ciclo de CY grabado + SPECIES s de sangre;
#   3. tabla: ignición, trombina y fibrina por fármaco.
#
# Niveles de los fármacos, por omisión a IGUAL EFECTO: los tres alargan lo
# mismo el tiempo de coagulación del plasma en 0D (conversión C = G_0/2 con
# 5 pM de FT, sin pared ni flujo, la química v2.4 de ptagx/chemistry.inc),
# 1.8 veces el control (59 s -> 107 s), del orden de un INR de 2 a 3. Así la
# figura compara cómo actúa cada uno en la orejuela y no cuánto se dio:
#   W    warfarina w = 0.7 (P_0, k_XI y r_C por 1 - w)
#   IIA  anti-IIa directo (dabigatrán), I_T = 43 nM con K_d = 10 nM
#   XA   anti-Xa directo (apixabán, rivaroxabán), C_X/K = 2.4
# Para niveles clínicos de valle (estimaciones por revisar): XA=18
# (rivaroxabán 20 mg/día), W=0.65; el anti-IIa clínico en nM queda por fijar.
#
# Variables: DOSE (obligatoria), XA (2.4), IIA (43 nM), W (0.7), DRUGS ("none xa
# iia w"), RHYTHMS (FA; "SR FA" para ambos), DIR (~/runs/v22_fine), MESH
# (~/gpu/meshes/Fine15M.mesh), BIN, SPIN (8),
# CYCLES (6), SPECIES (600 s), DT (0.1 s), REPLAY (10), REGION, P_IN_SR
# (1200), P_IN_FA (900), EXTRA, TAG (v24). El modelo, con los valores del
# ejecutable. El flujo se reutiliza entre versiones; las especies llevan TAG en
# el nombre (ptagx_v24_FA_d0.3_iia), así no se confunden con las de la v2.2.
#
# WALL=membrane: pared móvil pasiva. El flujo es una sola corrida FSI de
# FSI_CYCLES (3) ciclos desde el reposo, fsi_<ritmo>.cycle, y las especies la
# reproducen (TAG pasa a v24fsi). STEPS=425 (2 ms) la deja en la mitad.
# FSI_ITS (60000): tope de iteraciones del solver lineal en el FSI; en la malla
# fina, al cerrarse la válvula, Jacobi por vértice pide varios miles por paso.
# Con EXTRA="tolerance=1e-7" hace un 20 % menos (malla chica: desplazamiento
# máximo igual a 6e-4 relativo).
set -uo pipefail
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
export LC_ALL=C

DOSE=${DOSE:?"fija DOSE, la dosis crítica en unidades de Kastrup (p. ej. DOSE=1)"}
RUNS=${RUNS:-$HOME/runs}
DIR=${DIR:-$RUNS/v22_fine}
MESH=${MESH:-$HOME/gpu/meshes/Fine15M.mesh}
BIN=${BIN:-${RODIN_BIN:-$HOME/gpu/rodin/build-cuda/examples/Kokkos/Heart}/KokkosAtriumThrombosisPETSc}
XA=${XA:-2.4}
IIA=${IIA:-43}
W=${W:-0.7}
DRUGS=${DRUGS:-"none xa iia w"}
RHYTHMS=${RHYTHMS:-FA}
SPIN=${SPIN:-8}
CYCLES=${CYCLES:-6}
SPECIES=${SPECIES:-600}
DT=${DT:-0.1}
REPLAY=${REPLAY:-10}
REGION=${REGION:-44,188.4,-197.3,13}
P_IN_SR=${P_IN_SR:-1200}
P_IN_FA=${P_IN_FA:-900}
PERIOD=${PERIOD:-0.85}
STEPS=${STEPS:-850}
EXTRA=${EXTRA:-}
WALL=${WALL:-rigid}
FSI_CYCLES=${FSI_CYCLES:-3}
FSI_ITS=${FSI_ITS:-60000}
[ "$WALL" = membrane ] && TAG=${TAG:-v24fsi}
TAG=${TAG:-v24}
KASTRUP=4e-13

log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -x "$BIN" ] || die "no encuentro el ejecutable $BIN"
[ -f "$MESH" ] || die "no encuentro la malla $MESH"
grep -aq "kd_iia" "$BIN" || die "el ejecutable es anterior a la v2.4: recompilar"
mkdir -p "$DIR" && cd "$DIR" || die "no puedo entrar en $DIR"

COMMON="steps=$STEPS period=$PERIOD region=$REGION $EXTRA"
pressure() { [ "$1" = "FA" ] && echo "$P_IN_FA" || echo "$P_IN_SR"; }
drug() {
  case $1 in
    none) echo "" ;;
    xa) echo "c_xa=$XA" ;;
    iia) echo "i_iia=$(awk -v n="$IIA" 'BEGIN { printf "%g", n * 1e-6 }') kd_iia=1e-5" ;;
    w) echo "warfarin=$W" ;;
    *) die "fármaco desconocido: $1 (none, xa, iia, w)" ;;
  esac
}
for f in $DRUGS; do drug "$f" > /dev/null; done

# Una corrida de flujo, retomada desde su punto de reinicio si se cae.
flow() {
  local name=$1; shift
  [ -f "$name.done" ] && { log "$name: ya está"; return 0; }
  for try in 1 2 3; do
    local restart=""
    [ -f "$name.restart" ] && restart="restart=$name.restart"
    log "$name: $* $restart"
    "$BIN" "$MESH" output="$name" $COMMON "$@" $restart species=0 \
      output_every=$STEPS > "$name.log" 2>&1 && { touch "$name.done"; return 0; }
    log "$name: cayó (intento $try/3)"; tail -3 "$name.log" | sed 's/^/    /'
    [ -f "$name.restart" ] || break
  done
  return 1
}

# 1. Flujo desarrollado por ritmo.
# Pared móvil: una corrida FSI desde el reposo deja su último ciclo en
# fsi_<ritmo>.cycle. Si se cayó, sigue desde el último ciclo que alcanzó a
# guardar en fsi_<ritmo>.restart (el paso está en los bytes 16 a 23).
fsi() {
  local name=fsi_$1
  [ -f "$name.done" ] && { log "$name: ya está"; return 0; }
  local resume="" cycles=$FSI_CYCLES step=0 ran=0
  if [ -f "$name.restart" ]; then
    step=$(od -An -tu8 -j16 -N8 "$name.restart" | tr -d ' ')
    ran=$((step / STEPS))
    if [ "$ran" -ge 1 ] && [ "$ran" -lt "$FSI_CYCLES" ]; then
      resume="restart=$name.restart"
      cycles=$((FSI_CYCLES - ran))
      [ -f "$name.csv" ] && mv -f "$name.csv" "$name.hasta$step.csv"
    fi
  fi
  if [ -n "$resume" ]; then
    log "$name: pared móvil, sigue en el ciclo $((ran + 1)) de $FSI_CYCLES (paso $step)"
    echo "=== sigue desde el paso $step ===" >> "$name.log"
  else
    log "$name: pared móvil, $FSI_CYCLES ciclos"
    : > "$name.log"
  fi
  "$BIN" "$MESH" output="$name" max_iterations=$FSI_ITS $COMMON fluid=CY order=1 wall=membrane \
    cycles=$cycles $resume p_in=$2 species=0 replay_every=$REPLAY \
    cycle_out="$name.cycle" output_every=$STEPS >> "$name.log" 2>&1 && touch "$name.done"
}

for rhythm in $RHYTHMS; do
  p=$(pressure "$rhythm")
  if [ "$WALL" = membrane ]; then
    fsi "$rhythm" "$p" || die "no terminó el FSI de $rhythm (ver fsi_$rhythm.log)"
    continue
  fi
  flow "spin_$rhythm" fluid=N cycles=$SPIN p_in=$p || die "no arrancó el flujo de $rhythm"
  [ -f "cy_$rhythm.done" ] || cp -f "spin_$rhythm.restart" "cy_$rhythm.restart"
  flow "cy_$rhythm" fluid=CY cycles=$CYCLES p_in=$p || die "no convergió el CY de $rhythm"
done

# 2. Especies: misma carga j_X, un fármaco por corrida.
jx=$(python3 -c "print($DOSE * $KASTRUP)")
for rhythm in $RHYTHMS; do
  p=$(pressure "$rhythm")
  for f in $DRUGS; do
    name="ptagx_${TAG}_${rhythm}_d${DOSE}_$f"
    [ -f "$name.done" ] && { log "$name: ya está"; continue; }
    if [ "$WALL" = membrane ]; then
      source="cycle=fsi_$rhythm.cycle"
    else
      cp -f "cy_$rhythm.restart" "$name.restart"
      source="restart=$name.restart"
    fi
    log "$name: j_x=$jx $(drug "$f")"
    "$BIN" "$MESH" output="$name" $COMMON fluid=CY cycles=1 p_in=$p \
      $source species=1 species_time=$SPECIES species_dt=$DT \
      replay_every=$REPLAY j_x="$jx" $(drug "$f") \
      checkpoint_every=$((STEPS * 1000)) output_every=$STEPS species_every=100 \
      > "$name.log" 2>&1 && touch "$name.done" || log "$name: FALLÓ"
    grep -E "^\[species\]" "$name.log" | tail -3 | sed 's/^/    /'
  done
done

# 3. Tabla: ignición (del log), pico de trombina y fibrina al final (del CSV).
python3 - "$DOSE" "$RHYTHMS" "$DRUGS" "$TAG" << 'EOF' | tee "summary_${TAG}_d$DOSE.md"
import csv, re, sys
dose, rhythms, drugs, tag = sys.argv[1], sys.argv[2].split(), sys.argv[3].split(), sys.argv[4]
label = {"none": "sin fármaco", "xa": "anti-Xa", "iia": "anti-IIa", "w": "warfarina"}
print(f"Dosis j_X = {dose} Kastrup, flujo CY\n")
for r in rhythms:
    print(f"| {r} | ignición (s) | T máx (nM) | T activa máx (nM) | fibrina total | "
          "fibrina orejuela |")
    print("|---|---|---|---|---|---|")
    for f in drugs:
        n = f"ptagx_{tag}_{r}_d{dose}_{f}"
        try:
            rows = list(csv.DictReader(open(n + "_species.csv")))
            last = rows[-1]
            log = open(n + ".log").read()
        except (OSError, IndexError):
            print(f"| {label[f]} | - | - | - | - | - |"); continue
        m = re.search(r"ignited at t = ([0-9.eE+-]+)", log)
        peak = max(float(x["maxThrombin"]) for x in rows)
        active = max(float(x["maxActive"]) for x in rows)
        print(f"| {label[f]} | {m.group(1) if m else 'no'} | {peak * 1e6:.1f} | "
              f"{active * 1e6:.1f} | "
              f"{float(last['fibrin']):.3e} | {float(last['fibrinRegion']):.3e} |")
    print()
EOF
log "listo: $DIR, campos en ptagx_*.xdmf, series en *_species.csv"
