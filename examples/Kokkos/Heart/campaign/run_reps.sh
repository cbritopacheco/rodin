#!/bin/bash
# Réplicas: la muestra es el arranque, no el latido.
#
# Cada réplica parte GNPt, PTTt y GNPo del MISMO estado, tomado de una corrida
# newtoniana a distintos ciclos (separados 4 ciclos), y los corre 8 ciclos; los
# 4 primeros se descartan. El efecto de una réplica es la media de ln(A/B) de
# sus ciclos útiles y el intervalo sale de la dispersión ENTRE réplicas. La
# corrida original (arranque spin) cuenta como réplica 0, con todos sus ciclos.
#
# Uso, después de run_sweep.sh (o de la campaña run_blood.sh con GNPo):
#   nohup bash run_reps.sh > reps.log 2>&1 &
#   bash run_reps.sh summary
#   touch BASE/reps/STOP            detiene al final del bloque
# Variables: BASE (~/runs/sweep; en la 5090, ~/runs/blood), REPS (6).
set -uo pipefail
export LC_ALL=C PYTHONUSERBASE=${PYTHONUSERBASE:-$HOME/.local}
BASE=$(cd "${BASE:-$HOME/runs/sweep}" && pwd) || exit 1
REPS=${REPS:-6}
ROOT=$BASE/reps
log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { log "ERROR: $*"; exit 1; }
SCRIPTS=$BASE/scripts; [ -f "$SCRIPTS/run_blood.sh" ] || SCRIPTS=$HOME/runs
[ -f "$SCRIPTS/run_blood.sh" ] || die "no encuentro run_blood.sh"
mkdir -p "$ROOT"

summary() {
  python3 - "$BASE" "$SCRIPTS" << 'PY'
import math, os, sys
base, scripts = sys.argv[1:]
sys.path.insert(0, scripts)
import blood_stats as B
MAIN = [("regionOsi", "OSI"), ("regionStasis", "estasis")]
REST = [("regionTawss", "TAWSS"), ("regionLowTawssArea", "área TAWSS<0,04"), ("osi", "OSI, toda la pared")]
PAIRS = [("PTTt", "GNPt"), ("GNPo", "GNPt"), ("PTTt", "GNPo")]
D = {}
for name, d in [("0", base)] + [(str(k), f"{base}/reps/r{k}") for k in range(1, 100)]:
    for f in ("GNPt", "PTTt", "GNPo"):
        p = f"{d}/bl_{f}"
        if os.path.exists(p + ".parts"):
            os.chdir(d)
            x, first, _ = B.load(f"bl_{f}")
            D[name, f] = ({m: {c: v for c, v in x[m].items() if c >= first + 4} for m, _ in MAIN + REST})
reps = sorted({r for r, _ in D}, key=int)
def effect(r, a, b, m):
    if (r, a) not in D or (r, b) not in D:
        return None
    x, y = D[r, a][m], D[r, b][m]
    # Las medias de cada corrida: tras divergir, los ciclos no están pareados.
    x = [v for v in x.values() if v > 0]; y = [v for v in y.values() if v > 0]
    if len(x) < 4 or len(y) < 4:
        return None
    return math.log(sum(x) / len(x)) - math.log(sum(y) / len(y))
out = []
for a, b in PAIRS:
    out += [f"{a} respecto de {b}, orejuela: efecto por réplica (%) y media con IC 95 % entre réplicas"]
    for m, t in MAIN + REST:
        e = [(r, effect(r, a, b, m)) for r in reps]
        e = [(r, v) for r, v in e if v is not None]
        if not e:
            continue
        v = [x for _, x in e]; n = len(v); mean = sum(v) / n
        line = f"  {t:20s}" + " ".join(f"{100 * math.expm1(x):+6.1f}" for x in v)
        if n >= 3:
            h = B.tq(n - 1) * math.sqrt(sum((x - mean) ** 2 for x in v) / (n - 1) / n)
            p = [100 * math.expm1(q) for q in (mean, mean - h, mean + h)]
            line += f"   | {p[0]:+.1f} [{p[1]:+.1f}, {p[2]:+.1f}] n={n}" + (" *" if p[1] * p[2] > 0 else "")
        out.append(line)
    out.append("")
out.append("Medidas decididas de antemano: OSI y estasis de la orejuela. Las demás son descriptivas.")
print("\n".join(out)); open(f"{base}/reps/reps_summary.txt", "w").write("\n".join(out) + "\n")
PY
}
if [ "${1:-}" = summary ]; then summary; exit $?; fi

set +u; source "$HOME/gpu/env.sh"; set -u
cd "$BASE" || exit 1
[ -s Atrium.mesh ] && [ -s spin.parts ] || die "$BASE no tiene malla o arranque"
for f in GNPt PTTt GNPo; do [ -f "bl_${f}_b4.done" ] || die "falta terminar $f en $BASE"; done
busy() { nvidia-smi --query-compute-apps=used_memory --format=csv,noheader,nounits 2> /dev/null | awk '$1 + 0 > 500 {b = 1} END {exit !b}'; }
while busy || pgrep -f "run_blood.sh" > /dev/null; do log "la GPU tiene otro trabajo; espero"; sleep "${WAIT:-600}"; done

R="0.0063,0.0029"; M="modes_eta=0.060,$R+modes_lambda=7,0.047,0.005+modes_epsilon=0.65,1,1"
O="modes_eta=0.0000335,0.00371,0.0048+modes_lambda=0.5,0.05,0.005+modes_epsilon=0.0111,1.11,1.52"
FREE=$(df -BG --output=avail . | tail -1 | tr -dc 0-9); OUT=50; [ "$FREE" -lt 250 ] && OUT=850
log "réplicas: $REPS en $BASE; $FREE GB libres, campos 3D cada $OUT pasos"

campaign() {   # campaign <carpeta> <reinicio> <variables de run_blood.sh>
  local d=$1 from=$2; shift 2
  mkdir -p "$d" && ln -sfn "$BASE/Atrium.mesh" "$d/Atrium.mesh"
  ln -sfn "$from" "$d/start.restart"; echo start > "$d/spin.parts"
  touch "$d/spin.done" "$d/verify.done"; [ -s "$d/blood_models.txt" ] || echo - > "$d/blood_models.txt"
  [ -f "$ROOT/STOP" ] && touch "$d/STOP"
  env RUNS="$SCRIPTS" DIR="$d" MORE="" BLOCK=4 SKIP=4 MIN=99 SOLVER=jacobi OUT_EVERY=$OUT "$@" \
    bash "$SCRIPTS/run_blood.sh" >> "$d/run.log" 2>&1
}
last() { echo "$1/$(tail -1 "$1/$2.parts").restart"; }   # reinicio final de un bloque

SPINCK=$(last "$BASE" spin)
for k in $(seq 1 "$REPS"); do
  [ -f "$ROOT/STOP" ] && { log "STOP"; exit 0; }
  # Estado inicial: N tras 4k ciclos desde el arranque; si la campaña ya tiene N, el suyo.
  if [ -f "$BASE/bl_N_b$k.done" ] && [ -s "$(last "$BASE" bl_N_b$k)" ]; then
    from=$(last "$BASE" bl_N_b$k)
  else
    # Los bloques de N que ya existen en la campaña se continúan, no se repiten.
    first=$SPINCK; have=0
    while [ -f "$BASE/bl_N_b$((have + 1)).done" ]; do have=$((have + 1)); done
    [ $have -gt 0 ] && first=$(last "$BASE" bl_N_b$have)
    if [ ! -f "$ROOT/N/bl_N_b$((k - have)).done" ]; then
      log "N, ciclos $((4 * k - 3)) a $((4 * k)) (arranque de la réplica $k)"
      campaign "$ROOT/N" "$first" FLUIDS=N CASES="" PAIRS=x/y MAX=$((4 * (k - have))) || die "falló N: ver $ROOT/N/run.log"
    fi
    [ -f "$ROOT/N/bl_N_b$((k - have)).done" ] || { log "detenido"; exit 0; }
    from=$(last "$ROOT/N" bl_N_b$((k - have)))
  fi
  log "réplica $k desde $from"
  campaign "$ROOT/r$k" "$from" FLUIDS=" " CASES="GNPt:GNP:$M PTTt:PTT:$M GNPo:GNP:$O" \
    PAIRS="PTTt/GNPt,GNPo/GNPt,PTTt/GNPo" MAX=8 || die "falló la réplica $k: ver $ROOT/r$k/run.log"
  [ -f "$ROOT/r$k/bl_GNPo_b2.done" ] || { log "detenido"; exit 0; }
  summary > /dev/null 2>&1; log "réplica $k lista"
done
summary
log "fin"
