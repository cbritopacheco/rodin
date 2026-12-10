#!/usr/bin/env bash
# Batería E1-E5 de PTAGX-c en un computador sin GPU (pensado para macOS, sirve
# en Linux): compila PTAGXBench si falta, corre los tests y abre el informe.
#
#   bash bench_mac.sh                     # E1-E5 con PTAGX_MODEL=final
#   ONLY=E1,E2 bash bench_mac.sh          # algunos tests
#   PTAGX_MODEL=fxi:0.2 bash bench_mac.sh # otro juego de parámetros
#   BUILD=0 RUN=0 bash bench_mac.sh       # solo rehacer el informe
#
# Cada test escribe en <test>/results_<tag> (no toca los results/ versionados)
# y su log en <test>/run_<tag>.log. Los casos ya hechos no se repiten (FORCE=1
# los repite). El informe queda en report_<tag>/index.html.
#
# Variables: ONLY, JOBS (simulaciones en paralelo; por defecto los núcleos de
# rendimiento), PTAGX_MODEL, TAG, BUILD (1), RUN (1), SHOW (1), FORCE (0),
# BUILD_DIR (<repo>/build), CMAKE_ARGS (se agregan al configurar).
# E6 no está implementado en este banco.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../../../.." && pwd)
BUILD_DIR=${BUILD_DIR:-$REPO/build}
export PTAGX_MODEL=${PTAGX_MODEL:-final}
TAG=${TAG:-$(echo "$PTAGX_MODEL" | tr ':.' '__')}
ONLY=${ONLY:-E1,E2,E3,E4,E5}
BUILD=${BUILD:-1}
RUN=${RUN:-1}
SHOW=${SHOW:-1}
FORCE=${FORCE:-0}
ncores() { sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || sysctl -n hw.physicalcpu 2>/dev/null \
  || nproc 2>/dev/null || echo 4; }
JOBS=${JOBS:-$(ncores)}
EXE="$BUILD_DIR/examples/Heart/Thrombosis/PTAGXBench/PTAGXBench"
export PTAGP_EXE=${PTAGP_EXE:-$EXE}
# Cada caso es un proceso MPI de 1 rango; sin --bind-to none Open MPI puede
# fijar todos los casos al mismo núcleo.
export PTAGP_MPIRUN=${PTAGP_MPIRUN:-mpirun --bind-to none -n 1}
PY=${PYTHON:-python3}

die() { echo "ERROR: $*" >&2; exit 1; }
script_of() {
  case $1 in
    E1) echo E1_CAT/run_E1.py ;;
    E2) echo E2_Thrombodynamics/run_E2.py ;;
    E3) echo E3_DOAC/run_E3.py ;;
    E4) echo E4_PatchThreshold/run_E4.py ;;
    E5) echo E5_ShearThreshold/run_E5.py ;;
    E6) die "E6 (flujo y crecimiento del trombo) no está implementado en este banco" ;;
    *) die "test desconocido: $1" ;;
  esac
}

needs_bench=0
for t in ${ONLY//,/ }; do script_of "$t" > /dev/null; [ "$t" != E1 ] && needs_bench=1; done

$PY -c "import numpy, matplotlib" 2>/dev/null \
  || die "falta numpy/matplotlib: $PY -m pip install --user numpy matplotlib"

if [ "$BUILD" = 1 ] && [ "$needs_bench" = 1 ] && [ "$RUN" = 1 ]; then
  echo "== PTAGXBench en $BUILD_DIR  $(date +%H:%M)"
  command -v mpicxx > /dev/null || die "falta MPI (brew install open-mpi)"
  if [ ! -f "$BUILD_DIR/CMakeCache.txt" ]; then
    GEN=""; command -v ninja > /dev/null && GEN="-G Ninja"
    # PETSc compilado a mano (PETSC_DIR/PETSC_ARCH, por defecto ~/petsc) y
    # HDF5/OpenMP de Homebrew; los recursos LFS no hacen falta para el banco.
    # Se usa "set --" y no un arreglo: con set -u, bash 3.2 no expande uno vacío.
    PETSC_DIR=${PETSC_DIR:-$HOME/petsc}; PETSC_ARCH=${PETSC_ARCH:-arch-darwin-c-opt}
    set --
    lib=$(ls "$PETSC_DIR/$PETSC_ARCH"/lib/libpetsc.dylib "$PETSC_DIR/$PETSC_ARCH"/lib/libpetsc.so 2> /dev/null | head -1)
    [ -n "$lib" ] && set -- "-DPETSc_INCLUDE_DIR=$PETSC_DIR/include;$PETSC_DIR/$PETSC_ARCH/include" "-DPETSc_LIBRARY=$lib"
    [ -d /opt/homebrew/opt/hdf5 ] && set -- "$@" "-DCMAKE_PREFIX_PATH=/opt/homebrew/opt/hdf5;/opt/homebrew/opt/libomp"
    # shellcheck disable=SC2086
    cmake -S "$REPO" -B "$BUILD_DIR" $GEN -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER="$(command -v mpicc)" -DCMAKE_CXX_COMPILER="$(command -v mpicxx)" \
      -DRODIN_USE_MPI=ON -DRODIN_USE_PETSC=ON -DRODIN_BUILD_EXAMPLES=ON \
      -DRODIN_INSTALL_RESOURCES=OFF "$@" ${CMAKE_ARGS:-} \
      || die "cmake falló"
  fi
  # Si ya está al día no hace nada; si cambió algún CMakeLists, reconfigura solo.
  cmake --build "$BUILD_DIR" --target PTAGXBench -j "$(ncores)" || die "no compiló PTAGXBench"
  [ -x "$PTAGP_EXE" ] || die "no está $PTAGP_EXE"
fi

if [ "$RUN" = 1 ]; then
  cd "$HERE" || exit 1
  extra=""; [ "$FORCE" = 1 ] && extra="--force"
  for t in ${ONLY//,/ }; do
    s=$(script_of "$t"); d=$(dirname "$s")/results_$TAG; log=$(dirname "$s")/run_$TAG.log
    t0=$(date +%s)
    echo "===== $t (PTAGX_MODEL=$PTAGX_MODEL, $JOBS en paralelo) -> $d  $(date +%H:%M)"
    # shellcheck disable=SC2086
    $PY "$s" --jobs "$JOBS" --out "$d" $extra > "$log" 2>&1 || echo "  $t: ERROR (ver $HERE/$log)"
    [ -f "$d/verdict.md" ] && cat "$d/verdict.md"
    echo "  [$t: $(( ($(date +%s) - t0) / 60 )) min]"
  done
fi

if [ "$SHOW" = 1 ]; then
  $PY "$HERE/show_bench.py" --tag "$TAG" --tests "$ONLY" || die "no pude armar el informe"
  page="$HERE/report_$TAG/index.html"
  if [ -f "$page" ]; then
    command -v open > /dev/null && open "$page" || echo "Informe: $page"
  fi
fi
