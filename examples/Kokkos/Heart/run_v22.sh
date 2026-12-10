#!/bin/bash
# PTAGX-c v2.2 de punta a punta, en dos etapas y sin pausa.
#
#   1. compila y corre los tests de CPU (segundos, sin GPU);
#      si alguno falla no se compila ni se corre nada;
#   2. recompila el solver y el remallador;
#   3. ETAPA GRUESA: barrido de dosis sobre la malla que ya tienes;
#   4. remalla a CELLS celdas, graduada hacia la orejuela;
#   5. ETAPA FINA: el mismo barrido sobre la malla nueva.
#
# La etapa fina recalcula su propio flujo: malla distinta, flujo distinto. Eso
# es lo que cuesta, no las especies.
#
# Uso:
#   nohup bash run_v22.sh > ~/v22.log 2>&1 &
#   tail -f ~/v22.log
#
# Variables: MESH, CELLS (1500000), RATIO (2.5), DOSES, STOP_AFTER (coarse|fine),
# HEART, BUILD, y las de run_thrombosis.sh.
set -uo pipefail

HEART=${HEART:-$HOME/gpu/rodin/examples/Kokkos/Heart}
BUILD=${BUILD:-$HOME/gpu/rodin/build-cuda}
MESH=${MESH:-${ATRIUM_MESH:-$HOME/gpu/meshes/Coarse.mesh}}
FINE_MESH=${FINE_MESH:-$HOME/gpu/meshes/Fine15M.mesh}
CELLS=${CELLS:-1500000}
RATIO=${RATIO:-2.5}
REGION=${REGION:-44,188.4,-197.3,13}
DOSES=${DOSES:-"0.3 1 3 10"}
RHYTHMS=${RHYTHMS:-"SR FA"}
STOP_AFTER=${STOP_AFTER:-fine}

# El modelo es el de los valores por omisión del ejecutable (v2.2); cualquier
# variable de run_thrombosis.sh (TAU_A, K_TAU, BETA, F_XI, ...) se pasa tal cual.
SPIN=${SPIN:-6}
CYCLES=${CYCLES:-3}
SPECIES=${SPECIES:-600}
FLUID=${FLUID:-CY}

say() { echo; echo "=====[ $* ]====="; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -d "$HEART" ] || die "no encuentro $HEART"
[ -f "$MESH" ] || die "no encuentro la malla $MESH"
cd "$HEART" || die "no puedo entrar en $HEART"

# El mismo entorno que run_thrombosis.sh: CUDA, Kokkos y PETSc en el PATH.
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
if ! command -v nvcc > /dev/null 2>&1; then
  for c in "$HOME"/gpu/cuda-*/bin /usr/local/cuda/bin; do
    [ -x "$c/nvcc" ] && { export PATH="$c:$PATH"; break; }
  done
fi

# ------------------------------------------------------------- 1. los tests
say "1/5  tests de CPU"
for t in formulation chem film mesh residence distal e1; do
  g++ -O2 -std=c++17 -I. -o "/tmp/rodin_test_$t" "test_$t.cpp" || die "test_$t no compila"
  out=$("/tmp/rodin_test_$t") || true
  echo "$out" | sed 's/^/  /'
  echo "$out" | tail -1 | grep -q "all checks passed" \
    || die "test_$t FALLÓ: no se compila ni se corre nada más"
done
echo
echo "  todos pasan."

# ------------------------------------------------------------ 2. compilar
say "2/5  compilando"
command -v nvcc > /dev/null 2>&1 \
  || die "no encuentro nvcc: carga ~/gpu/env.sh o agrega CUDA/bin al PATH"
cmake --build "$BUILD" --target KokkosAtriumThrombosisPETSc -j \
  || die "el solver no compila"
BIN=$BUILD/examples/Kokkos/Heart/KokkosAtriumThrombosisPETSc
[ -x "$BIN" ] || die "no quedó el ejecutable en $BIN"
grep -aq "transportReact" "$BIN" || die "el ejecutable no es el de la v2.2"

REMESH=$BUILD/examples/Kokkos/Heart/KokkosAtriumRemesh
if [ "$STOP_AFTER" != "coarse" ]; then
  cmake --build "$BUILD" --target KokkosAtriumRemesh -j \
    || die "el remallador no compila (¿Rodin::MMG está activo?)"
  [ -x "$REMESH" ] || die "no quedó el remallador en $REMESH"
fi

common_env() {
  export FLUID RHYTHMS DOSES SPIN CYCLES SPECIES REGION
}

report() {
  local dir=$1
  echo
  echo "  --- $dir ---"
  grep -hE "tau_R (converged|DID NOT)|pinned" "$dir"/ptagx_*.log 2>/dev/null \
    | sed 's/^/  /' | sort -u
  python3 - "$dir" <<'EOF'
import csv, glob, os, sys
d = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(d, "ptagx_*_species.csv"))):
    name = os.path.basename(f).replace("_species.csv", "").replace("ptagx_", "")
    r = list(csv.DictReader(open(f)))
    if not r:
        continue
    last = r[-1]
    ig = next((x["tBlood"] for x in r if float(x["maxThrombin"]) >= 1e-4), "no")
    # I_dist tras el encendido, no al final: el protocolo de la seccion 7
    # distingue un frente distal estable de un espejismo temprano.
    after = [x for x in r if float(x["maxThrombin"]) >= 1e-4]
    idx = [float(x["distalIndex"]) for x in after if float(x["distalIndex"]) > 0]
    rows.append((name, ig, 1e6 * float(last["maxThrombin"]),
                 float(last["minProthrombinRegion"]),
                 idx[0] if idx else 0, idx[-1] if idx else 0))
if rows:
    print("  caso      enciende   maxT      minP orejuela   I_dist tras   I_dist final")
    for n, ig, mt, mp, i0, i1 in rows:
        print(f"  {n:<9} {ig:>7} s  {mt:7.1f} nM  {mp:11.3g}  {i0:11.3f}  {i1:12.3f}")
EOF
}

# --------------------------------------------------------- 3. etapa gruesa
say "3/5  etapa gruesa: $MESH"
DIR_COARSE=${DIR_COARSE:-$HOME/runs/v22_coarse}
common_env
MESH=$MESH DIR=$DIR_COARSE bash "$HEART/run_thrombosis.sh" \
  || die "la etapa gruesa falló"
report "$DIR_COARSE"

if [ "$STOP_AFTER" = "coarse" ]; then
  say "detenido tras la etapa gruesa, como se pidió"
  exit 0
fi

# ------------------------------------------------------------ 4. remallar
say "4/5  remallando a $CELLS celdas, graduada hacia la orejuela"
if [ -f "$FINE_MESH" ]; then
  echo "  $FINE_MESH ya existe, se reutiliza"
else
  mkdir -p "$(dirname "$FINE_MESH")"
  "$REMESH" in="$MESH" out="$FINE_MESH" cells="$CELLS" region="$REGION" \
    ratio="$RATIO" || die "el remallado falló"
fi
[ -f "$FINE_MESH" ] || die "no se generó $FINE_MESH"

# ----------------------------------------------------------- 5. etapa fina
say "5/5  etapa fina: $FINE_MESH"
DIR_FINE=${DIR_FINE:-$HOME/runs/v22_fine}
common_env
MESH=$FINE_MESH DIR=$DIR_FINE bash "$HEART/run_thrombosis.sh" \
  || die "la etapa fina falló"
report "$DIR_FINE"

say "listo"
echo "  gruesa: $DIR_COARSE"
echo "  fina:   $DIR_FINE"
echo
echo "  Lo que hay que mirar es I_dist. Por encima de 1 la fibrina es distal,"
echo "  que es lo clinico; por debajo esta en el cuello o la zona media. Si"
echo "  baja al subir la dosis, el frente esta limitado por sustrato y la"
echo "  dosis a la que I_dist deja de caer es la cota superior de j_X."
