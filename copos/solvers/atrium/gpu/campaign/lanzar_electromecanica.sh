#!/usr/bin/env bash
# Electromecánica de la aurícula en la GPU, sin flujo: compila
# KokkosAtriumElectromechanics de la rama COPOS en una carpeta aparte (no toca las
# otras compilaciones ni las corridas en marcha), lo prueba y corre las geometrías.
#
# Uso:
#   nohup bash lanzar_electromecanica.sh > ~/electromecanica.out 2>&1 &
# Relanzar la misma orden salta las geometrías terminadas.
#
# Variables (delante de la orden):
#   MALLAS  carpeta de las mallas ($HOME/gpu/meshes);
#   DIR     resultados ($HOME/runs/electromecanica);
#   GEOMS   solo esas, p. ej. GEOMS="Fine15M";
#   CYCLES  latidos (5);  EXTRA  más claves del programa, p. ej. EXTRA="wall_a=9e3";
#   BIN     un ejecutable ya compilado: no baja ni compila nada.
set -uo pipefail
export LC_ALL=C
G=${DIR_GPU:-$HOME/gpu}
OLD=${OLD:-$G/rodin}
NEW=${NEW:-$G/rodin_electromecanica}
MALLAS=${MALLAS:-$G/meshes}
DIR=${DIR:-$HOME/runs/electromecanica}
CYCLES=${CYCLES:-5}
GEOMS=${GEOMS:-"Fine15M Atrium_TCS1_3 Atrium_TCS3_11 Atrium_TCS4_11"}
log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

# Los sitios de activación y la punta de la orejuela de cada malla. Los de Fine15M son
# los de fábrica; los demás los propuso activation_sites.py por la forma.
sitios() {
  case $1 in
    Atrium_TCS1_3) echo "bachmann_site=1.69931,7.046,-34.1529 septal_site=-24.1778,-18.7083,0.881195 wall_apex=40.7304,-28.7278,24.2073,3.27";;
    Atrium_TCS3_11) echo "bachmann_site=4.27496,0.18376,-25.9066 septal_site=-29.6003,-11.5636,-2.71223 wall_apex=19.7779,-38.9465,29.6843,2.92";;
    Atrium_TCS4_11) echo "bachmann_site=-1.94526,12.3201,-21.3134 septal_site=-24.0635,-17.5723,1.12527 wall_apex=32.8572,-22.2629,20.4943,2.8";;
  esac
}

mkdir -p "$DIR" || die "no puedo crear $DIR"
for g in $GEOMS; do
  [ -f "$MALLAS/$g.mesh" ] || die "no encuentro $MALLAS/$g.mesh (pon MALLAS=/carpeta delante)"
done
if [ -f "$G/env.sh" ]; then
  # shellcheck disable=SC1091
  source "$G/env.sh"
fi

if [ -z "${BIN:-}" ]; then
  B=$NEW/build-cuda
  log "código en $NEW"
  git -C "$OLD" fetch --quiet origin COPOS || die "no pude bajar la rama COPOS"
  REV=$(git -C "$OLD" rev-parse FETCH_HEAD)
  git -C "$OLD" cat-file -e "$REV:copos/solvers/atrium/gpu/AtriumElectromechanics.cpp" 2> /dev/null \
    || die "la rama COPOS de GitHub aún no tiene este programa: falta subir el bundle nuevo"
  if [ -d "$NEW" ]; then
    git -C "$NEW" checkout --quiet --detach "$REV" || die "no pude actualizar $NEW"
  else
    GIT_LFS_SKIP_SMUDGE=1 git -C "$OLD" worktree add --quiet --detach "$NEW" "$REV" \
      || die "no pude crear $NEW"
  fi
  git -C "$NEW" submodule update --init --recursive > "$DIR/submodulos.log" 2>&1 \
    || die "submódulos: ver $DIR/submodulos.log"
  # Los mismos compiladores y bibliotecas de la compilación que ya funciona.
  cached() { sed -n "s/^$1:[A-Z]*=//p" "$OLD/build-cuda/CMakeCache.txt" | head -1; }
  cmake -S "$NEW" -B "$B" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="$(cached CMAKE_C_COMPILER)" -DCMAKE_CXX_COMPILER="$(cached CMAKE_CXX_COMPILER)" \
    -DCMAKE_PREFIX_PATH="$G/kokkos-install;$G/cudss;$G/petsc" -DPETSc_DIR="$G/petsc" \
    -DCUDAToolkit_ROOT="$(cached CUDAToolkit_ROOT)" \
    -DRODIN_USE_KOKKOS=ON -DRODIN_USE_CUDSS=ON -DRODIN_USE_PETSC=ON -DRODIN_USE_MPI=ON \
    -DRODIN_BUILD_EXAMPLES=ON -DRODIN_BUILD_UNIT_TESTS=OFF -DRODIN_BUILD_MANUFACTURED_TESTS=OFF \
    -DRODIN_BUILD_BENCHMARKS=OFF -DRODIN_INSTALL_RESOURCES=OFF -DRODIN_MULTITHREADED=OFF \
    -DRODIN_CODE_COVERAGE=OFF > "$DIR/configurar.log" 2>&1 \
    || { tail -15 "$DIR/configurar.log"; die "no configura"; }
  log "compilando (ver $DIR/compilar.log)"
  cmake --build "$B" -j 4 --target KokkosAtriumElectromechanics > "$DIR/compilar.log" 2>&1 \
    || { grep -a -m5 "error" "$DIR/compilar.log"; tail -5 "$DIR/compilar.log"; die "no compila"; }
  BIN=$B/copos/bin/KokkosAtriumElectromechanics
  log "prueba en una esfera (sangre, energía, contracción e inflado)"
  python3 "$NEW/copos/solvers/atrium/gpu/test_electromechanics_run.py" "$BIN" "$DIR/prueba" \
    > "$DIR/prueba.log" 2>&1
  bien=$?
  grep -aE "^(ok|FAIL|all passed)|FAILED" "$DIR/prueba.log"
  [ $bien -eq 0 ] || { tail -5 "$DIR/prueba.log"; die "la prueba falló: no corro las geometrías"; }
fi
[ -x "$BIN" ] || die "no encuentro el ejecutable $BIN"

fallos=0
for g in $GEOMS; do
  if [ -f "$DIR/$g.done" ]; then
    log "$g: ya estaba"
    continue
  fi
  log "$g: $CYCLES latidos"
  # shellcheck disable=SC2046,SC2086
  if ( cd "$DIR" && "$BIN" "$MALLAS/$g.mesh" output="$g" cycles="$CYCLES" $(sitios "$g") \
         ${EXTRA:-} > "$g.log" 2>&1 < /dev/null ); then
    touch "$DIR/$g.done"
    log "$g: $(grep -a '^\[end\]' "$DIR/$g.log")"
  else
    fallos=$((fallos + 1))
    log "$g: FALLÓ: $(grep -a 'Fatal error' "$DIR/$g.log" | tail -1 | cut -c1-300)"
  fi
done

log "último latido de cada geometría (volúmenes en mL)"
for g in $GEOMS; do
  [ -f "$DIR/$g.done" ] || continue
  tail -n 1 "$DIR/${g}_cycles.csv" | awk -F, -v g="$g" '{ printf "%-16s Vmax %.1f  inicio %.1f  Vmin %.1f  vaciado total %.1f %%  pasivo %.1f %%  activo %.1f %%\n",
    g, $2, $3, $4, 100 * $5, 100 * $6, 100 * $7 }'
done
exit $((fallos > 0))
