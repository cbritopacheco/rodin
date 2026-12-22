#!/bin/bash
# Barrido del tiempo de memoria a viscosidad estacionaria fija, y su control.
#
# En un modo PTT lineal la viscosidad estacionaria depende solo de eps lambda^2.
# El modo lento de PTTt (eta = 60 mPa s, lambda = 7 s, eps = 0.65) se repite con
# otro lambda y el mismo eps lambda^2: cambia la memoria, no la viscosidad, y
# GNPt es el gemelo sin memoria de todos los casos.
#   L01, L05, L2, L20   PTT con lambda = 0.1, 0.5, 2 y 20 s (7 s es PTTt)
#   GNPo                newtoniano generalizado con la viscosidad oscilatoria
#                       eta' de PTTt a la frecuencia cardíaca, no la estacionaria:
#                       si da lo mismo que PTTt, basta corregir la viscosidad
# Todo se genera en este PC a partir de la rama: malla, arranque y los gemelos
# GNPt y PTTt. No hace falta copiar nada de otro PC.
#
# Uso:
#   nohup bash run_sweep.sh > sweep.log 2>&1 &
#   bash run_sweep.sh summary            tabla y figura, en cualquier momento
#   touch ~/runs/sweep/STOP              detiene al final del bloque
# Se puede relanzar: salta lo hecho y retoma lo cortado.
# Variables: DIR (~/runs/sweep), MAX (16 ciclos), ONLY (los casos, p. ej.
# "GNPo L2 L05"; GNPt y PTTt van siempre), CELLS (1500000), SPIN (10 ciclos de
# arranque desde el reposo), SOLVER (auto; jacobi; schur), MESH_IN (una malla
# fina ya hecha; por defecto la de ~/gpu/meshes/Fine15M.mesh si existe).
set -uo pipefail
export LC_ALL=C
export PYTHONUSERBASE=${PYTHONUSERBASE:-$HOME/.local}
DIR=${DIR:-$HOME/runs/sweep}
CELLS=${CELLS:-1500000}
SPIN=${SPIN:-10}
MAX=${MAX:-16}
ONLY=${ONLY:-GNPo L2 L05 L01 L20}
SOLVER=${SOLVER:-auto}
WAIT=${WAIT:-600}
REPO=https://github.com/cbritopacheco/rodin
BRANCH=model/AtriumKokkos
HEART=examples/Kokkos/Heart
log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { log "ERROR: $*"; exit 1; }

REST="0.0063,0.0029"
modes() { echo "modes_eta=0.060,$REST+modes_lambda=$1,0.047,0.005+modes_epsilon=$2,1,1"; }
declare -A CASE=(
  [GNPt]="GNP:$(modes 7 0.65)" [PTTt]="PTT:$(modes 7 0.65)"
  [L01]="PTT:$(modes 0.1 3185)" [L05]="PTT:$(modes 0.5 127.4)"
  [L2]="PTT:$(modes 2 7.9625)" [L20]="PTT:$(modes 20 0.079625)"
  [GNPo]="GNP:modes_eta=0.0000335,0.00371,0.0048+modes_lambda=0.5,0.05,0.005+modes_epsilon=0.0111,1.11,1.52"
)

# ------------------------------------------------------------------ summary
summary() {
  cd "$DIR" && [ -f blood_effects.csv ] || { log "aún no hay blood_effects.csv"; return 1; }
  python3 - << 'PY'
import csv, math
LAM = {"L01": 0.1, "L05": 0.5, "L2": 2.0, "PTTt": 7.0, "L20": 20.0}
M = [("regionStasis", "estasis"), ("regionLowTawssArea", "área TAWSS<0,04"),
     ("regionTawss", "TAWSS"), ("regionOsi", "OSI")]
E = {(r["par"], r["medida"]): r for r in csv.DictReader(open("blood_effects.csv"))}
def ci(par, m):
    r = E.get((par, m))
    if r is None:
        return None
    x, h = math.log1p(float(r["efecto"])), float(r["semiancho"])
    return [100 * math.expm1(v) for v in (x, x - h, x + h)] + [int(r["n"])]
def cell(v):
    return "-".rjust(24) if v is None else f"{v[0]:+7.1f} [{v[1]:+6.1f},{v[2]:+6.1f}]".rjust(24)
out = ["Orejuela: efecto (%) e IC 95 %, región fija, misma viscosidad estacionaria",
       f"{'par':12s}{'lambda':>7s}{'lam/T':>7s}{'n':>4s}" + "".join(t.rjust(24) for _, t in M)]
for c, l in LAM.items():
    v = [ci(f"{c}/GNPt", m) for m, _ in M]
    if any(v):
        n = next(x[3] for x in v if x)
        out.append(f"{c + '/GNPt':12s}{l:7g}{l / 0.85:7.2f}{n:4d}" + "".join(map(cell, v)))
out += ["", "Control: ¿basta con la viscosidad oscilatoria?"]
for p in ("GNPo/GNPt", "PTTt/GNPo"):
    v = [ci(p, m) for m, _ in M]
    if any(v):
        n = next(x[3] for x in v if x)
        out.append(f"{p:12s}{'':14s}{n:4d}" + "".join(map(cell, v)))
out += ["", "Si GNPo/GNPt reproduce a PTTt/GNPt y PTTt/GNPo es compatible con 0, basta la viscosidad oscilatoria."]
print("\n".join(out)); open("sweep_summary.txt", "w").write("\n".join(out) + "\n")
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9})
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
    for a, (m, t) in zip(ax, M):
        for c, l in LAM.items():
            v = ci(f"{c}/GNPt", m)
            if v: a.errorbar(l / 0.85, v[0], [[v[0] - v[1]], [v[2] - v[0]]], fmt="o", color="k", ms=4, lw=1, capsize=2)
        v = ci("GNPo/GNPt", m)
        if v:
            a.axhspan(v[1], v[2], color="0.88", lw=0); a.axhline(v[0], color="0.5", lw=1, ls="--")
        a.axhline(0, color="k", lw=0.5); a.set_xscale("log")
        a.set_xlabel(r"$\lambda/T$"); a.set_title(t + " (%)", fontsize=9)
        a.tick_params(direction="in", which="both")
    fig.savefig("sweep.pdf"); fig.savefig("sweep.png", dpi=300)
except ImportError:
    pass
PY
}
if [ "${1:-}" = summary ]; then summary; exit $?; fi

ALL="GNPt PTTt"
for o in $ONLY; do
  [ -n "${CASE[$o]:-}" ] || die "caso desconocido: $o"
  case " $ALL " in *" $o "*) ;; *) ALL="$ALL $o" ;; esac
done
mkdir -p "$DIR/scripts" && cd "$DIR" || exit 1

# ------------------------------------------------------------------ 1. código
if [ ! -f "$HOME/gpu/env.sh" ]; then
  log "Rodin no está instalado: lo instalo (cerca de 1 h)"
  [ -d "$HOME/rodin_tmp" ] || git clone -q --depth 1 --branch $BRANCH $REPO "$HOME/rodin_tmp" || die "no pude clonar"
  SKIP_TEST=1 bash "$HOME/rodin_tmp/$HEART/campaign/install_rodin_gpu.sh" build > install.log 2>&1 \
    || die "la instalación falló: ver $DIR/install.log. Si faltan paquetes: bash ~/rodin_tmp/$HEART/campaign/install_rodin_gpu.sh deps"
fi
set +u; source "$HOME/gpu/env.sh"; set -u
BIN=$RODIN_BIN/KokkosAtriumRheologyPETSc
SRC=$HOME/gpu/rodin
if [ ! -s scripts/run_blood.sh ]; then
  git -C "$SRC" fetch -q origin $BRANCH || die "no pude traer $BRANCH"
  for f in blood_stats.py blood_models.py run_blood.sh; do
    git -C "$SRC" show "FETCH_HEAD:$HEART/campaign/$f" > "scripts/$f" || { rm -f "scripts/$f"; die "la rama no tiene $f"; }
  done
fi
if ! grep -aq 'cycles.csv' "$BIN" 2> /dev/null; then
  # Solo este archivo: el resto de la copia puede tener cambios sin commit.
  log "compilando el driver de reología"
  git -C "$SRC" fetch -q origin $BRANCH || die "no pude traer $BRANCH"
  git -C "$SRC" show "FETCH_HEAD:$HEART/AtriumRheology.cpp" > "$SRC/$HEART/AtriumRheology.cpp" || die "sin driver"
  cmake --build "$SRC/build-cuda" -j 4 --target KokkosAtriumRheologyPETSc > build.log 2>&1 \
    || die "no compila: ver $DIR/build.log"
  grep -aq 'cycles.csv' "$BIN" || die "el ejecutable sigue siendo el antiguo"
fi
# env.sh fija bcgsl y jacobi, y eso anula solver=schur.
export PETSC_OPTIONS="-use_gpu_aware_mpi 0 -ksp_bcgsl_ell 4"
python3 -c "import numpy" 2> /dev/null || die "falta numpy: sudo apt install python3-numpy python3-matplotlib"
log "ejecutable: ok; $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader | head -1)"

# ------------------------------------------------------------------ 2. malla
ntet() { grep -A1 -m1 '^ *Tetrahedra' "$1" | tail -1 | tr -d ' '; }
if [ ! -s Atrium.mesh ]; then
  FINE=${MESH_IN:-$HOME/gpu/meshes/Fine15M.mesh}
  if [ -s "$FINE" ]; then
    ln -sf "$FINE" Atrium.mesh
  else
    COARSE=${ATRIUM_MESH:-$HOME/gpu/meshes/Coarse.mesh}
    [ -s "$COARSE" ] || die "falta la malla gruesa $COARSE (la baja install_rodin_gpu.sh)"
    REMESH=$RODIN_BIN/KokkosAtriumRemesh
    if [ ! -x "$REMESH" ]; then
      log "compilando el remallador"
      cmake --build "$SRC/build-cuda" -j 4 --target KokkosAtriumRemesh > build_remesh.log 2>&1 \
        || die "el remallador no compila: ver $DIR/build_remesh.log"
    fi
    log "remallando a $CELLS celdas, más fina en la orejuela"
    "$REMESH" in="$COARSE" out=tmp.mesh cells="$CELLS" region=44,188.4,-197.3,13 ratio=2.5 > remesh.log 2>&1 \
      && [ -s tmp.mesh ] || die "el remallado falló: ver $DIR/remesh.log"
    mv tmp.mesh Atrium.mesh
  fi
fi
log "malla: $(ntet Atrium.mesh) celdas ($(readlink -f Atrium.mesh))"

# Otro cálculo en la GPU: un proceso con más de 500 MiB.
busy() { nvidia-smi --query-compute-apps=used_memory --format=csv,noheader,nounits 2> /dev/null | awk '$1 + 0 > 500 {b = 1} END {exit !b}'; }
while busy; do
  log "la GPU tiene otro trabajo; espero"; sleep "$WAIT"
done

# run_blood.sh vuelve a cargar env.sh: un env.sh propio conserva PETSC_OPTIONS.
mkdir -p home/gpu
printf 'source %q\nexport PETSC_OPTIONS=%q\n' "$HOME/gpu/env.sh" "$PETSC_OPTIONS" > home/gpu/env.sh
blood() { HOME=$DIR/home RUNS=$DIR/scripts DIR=$DIR FLUIDS=" " MORE="" SKIP=4 BLOCK=4 "$@" bash scripts/run_blood.sh; }
REGION=44,188.4,-197.3,13

smoke() {   # smoke <caso> <reposo|arranque>: 50 pasos; memoria, tiempo y energía
  local c=$1 out=smoke_$1_$2 fluid keys start=() mon r
  IFS=: read -r fluid keys <<< "${CASE[$c]}"
  [ "$2" = arranque ] && start=(restart="$SPINCK" init=steady)
  nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -lms 500 > mem.txt & mon=$!
  # shellcheck disable=SC2086
  "$BIN" Atrium.mesh fluid=$fluid ${keys//+/ } blood=ref "${start[@]}" cycles=1 t_end=0.05 p_in=900 transport=2 \
    tracers=1 region=$REGION solver=jacobi pc_lag=5 output_every=100000 checkpoint_every=100000 output=$out > $out.log 2>&1; r=$?
  kill $mon 2> /dev/null; wait $mon 2> /dev/null
  [ $r -eq 0 ] || die "la prueba de $c falló: $(grep -m1 -iE 'error|what|memory' $out.log | cut -c1-150) (ver $DIR/$out.log)"
  python3 - "$c" "$2" "$(sort -n mem.txt | tail -1)" << 'PY' > $out.txt || die "la prueba de $c no es sana: ver $DIR/$out.csv"
import csv, math, sys
c, mode, mem = sys.argv[1:]
r = list(csv.DictReader(open(f"smoke_{c}_{mode}.csv")))
k = [float(x["kineticEnergy"]) for x in r]
if len(r) < 50 or not all(map(math.isfinite, k)) or (mode == "arranque" and not 0.4 * k[0] < min(k) <= max(k) < 2 * k[0]):
    sys.exit(1)
s = sum(sum(float(x[q]) for q in ("rheology", "assembly", "solve")) for x in r[10:]) / len(r[10:])
print(f"{c} {s:.3f} s/paso, pico {mem} MiB")
PY
}

# ------------------------------------------------------------------ 3. cabe y anda, arranque, pruebas
if [ ! -f fit.done ]; then
  smoke PTTt reposo && touch fit.done
fi
log "prueba en la GPU: $(cat smoke_PTTt_reposo.txt)"
log "estimación: $(awk -v n="$(echo $ALL | wc -w)" -v m="$MAX" -v s="$SPIN" '{printf "%.0f h (%d casos de %d ciclos y %d de arranque)", $2 * 850 * (n * m + s) / 3600, n, m, s}' smoke_PTTt_reposo.txt) con Jacobi"
touch verify.done   # el cizalle simple se verifica abajo, caso por caso
if [ ! -f spin.done ]; then
  log "arranque: N desde el reposo, $SPIN ciclos"
  blood env START=ninguno SPIN=$((SPIN - 4)) CASES="" PAIRS=x/y MAX=0 SOLVER=jacobi > spin_run.log 2>&1
  [ -f spin.done ] || die "el arranque no terminó: ver $DIR/spin_run.log y $DIR/spin.log"
fi
SPINCK=$(tail -1 spin.parts).restart
[ -s "$SPINCK" ] || die "no encuentro $SPINCK"
log "arranque: ok ($SPINCK)"
if [ ! -f smoke.done ]; then
  for c in $ALL; do
    IFS=: read -r fluid keys <<< "${CASE[$c]}"
    if [ "$fluid" = PTT ]; then
      # shellcheck disable=SC2086
      "$BIN" Atrium.mesh fluid=PTT ${keys//+/ } verify=rheology output=vr_$c > vr_$c.log 2>&1
      log "$c, cizalle simple: error $(grep -h 'largest relative error' vr_$c.log | sed 's/.*= //')"
    fi
    smoke $c arranque
    log "prueba $(cat smoke_${c}_arranque.txt)"
  done
  touch smoke.done
fi

# ------------------------------------------------------------------ 4. solver lineal
if [ "$SOLVER" = auto ]; then
  if [ ! -f solver.pick ]; then
    c=PTTt; IFS=: read -r fluid keys <<< "${CASE[$c]}"
    for s in jacobi schur; do
      # shellcheck disable=SC2086
      timeout 3600 "$BIN" Atrium.mesh fluid=$fluid ${keys//+/ } blood=ref restart="$SPINCK" init=steady cycles=1 \
        p_in=900 transport=2 output_every=100000 checkpoint_every=100000 solver=$s pc_lag=5 t_end=0.17 output=pick_$s > pick_$s.log 2>&1 || rm -f pick_$s.csv
    done
    python3 - << 'PY' > solver.pick
import csv, os, sys
R = {}
for s in ("jacobi", "schur"):
    if os.path.exists(f"pick_{s}.csv"):
        r = list(csv.DictReader(open(f"pick_{s}.csv")))
        if len(r) >= 170:
            R[s] = (sum(float(x["solve"]) + float(x["assembly"]) for x in r[10:]) / len(r[10:]),
                    sum(float(x["iterations"]) for x in r[10:]) / len(r[10:]), float(r[-1]["kineticEnergy"]))
for s, v in R.items():
    print(f"  {s}: {v[0]:.3f} s/paso, {v[1]:.0f} iteraciones", file=sys.stderr)
ok = "schur" in R and "jacobi" in R and R["schur"][0] < 0.9 * R["jacobi"][0] \
    and abs(R["schur"][2] / R["jacobi"][2] - 1) < 1e-4
print("schur" if ok else "jacobi")
PY
  fi
  SOLVER=$(cat solver.pick)
fi
log "solver: $SOLVER"

# ------------------------------------------------------------------ 5. campaña
CASES=""; PAIRS="PTTt/GNPt"
for c in $ALL; do
  CASES="$CASES $c:${CASE[$c]}:GNPt"
  case $c in GNPt|PTTt) ;; *) PAIRS="$PAIRS,$c/GNPt" ;; esac
  [ $c = GNPo ] && PAIRS="$PAIRS,PTTt/GNPo"
done
# Campos 3D cada 50 pasos (~1.2 GB por ciclo); con poco disco, uno por ciclo.
FREE=$(df -BG --output=avail . | tail -1 | tr -dc 0-9)
if [ -z "${OUT_EVERY:-}" ]; then OUT_EVERY=50; [ "$FREE" -lt 150 ] && OUT_EVERY=850; fi
log "disco libre: $FREE GB; campos 3D cada $OUT_EVERY pasos"
campaign() { blood env START="$SPINCK" CASES="$CASES" PAIRS="$PAIRS" MIN=99 MAX=$MAX OUT_EVERY=$OUT_EVERY SOLVER=$1; }
campaign "$SOLVER"; r=$?
if [ $r -ne 0 ] && [ "$SOLVER" = schur ]; then
  log "falló con schur; sigo con jacobi"; echo jacobi > solver.pick; campaign jacobi; r=$?
fi
summary
exit $r
