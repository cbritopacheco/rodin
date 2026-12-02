#!/usr/bin/env bash
# PTAGX-c final contra Qureshi 2021 en la orejuela CW (ver compare_cw.py).
#
#   bash q1_cw_compare.sh                    # todo: 10 corridas + reporte
#   NOSEED=0 bash q1_cw_compare.sh           # solo el protocolo con semilla (6 corridas)
#   bash q1_cw_compare.sh --plot-only        # rehacer tablas y figuras
#   nohup bash q1_cw_compare.sh > cw.log 2>&1 &     # para dejarlo corriendo
#
# Un rango MPI por corrida, todas a la vez: la malla tiene ~1e4 celdas.
# Salida: results_cw/summary.md y results_cw/*.png
set -euo pipefail
cd "$(dirname "$0")"

REPO=$(cd ../../../../.. && pwd)
export PTAGX_EXE=${PTAGX_EXE:-$REPO/build/examples/Heart/Thrombosis/LeftAtrium2DPTAGX/LeftAtrium2DPTAGX}
# Sin --bind-to none, OpenMPI fija cada mpirun -n 1 al núcleo 0 y todas las
# corridas comparten un solo núcleo. Y un hilo de BLAS/OpenMP por proceso.
export PTAGP_MPIRUN=${PTAGP_MPIRUN:-"mpirun -n 1 --bind-to none"}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=${OUT:-$PWD/results_cw}
JOBS=${JOBS:-10}
CYCLES=${CYCLES:-60}
CYCLES_NOSEED=${CYCLES_NOSEED:-120}
JX=${JX:-1}                 # dosis del modelo final, en unidades de Kastrup (4e-13 mol/m2/s)
NOSEED=${NOSEED:-1}

if [ ! -x "$PTAGX_EXE" ]; then
  echo "No encuentro el ejecutable: $PTAGX_EXE" >&2
  echo "Compilar con:  cd $REPO/build && cmake . && make LeftAtrium2DPTAGX" >&2
  exit 1
fi
# El ejecutable tiene que conocer las opciones del modelo final.
if ! strings "$PTAGX_EXE" | grep -q -- "-ptag_tau_a_rel"; then
  echo "El ejecutable es anterior al modelo final (no conoce -ptag_tau_a_rel). Recompilar." >&2
  exit 1
fi
[ -f meshes/Q_CW.mesh ] || python3 make_qureshi_meshes.py

EXTRA=()
[ "$NOSEED" = "0" ] && EXTRA+=(--no-noseed)
echo "== CW: Qureshi, PTAGX-c anterior y PTAGX-c final; RS y FA; salida en $OUT"
python3 compare_cw.py --out "$OUT" --jobs "$JOBS" --cycles "$CYCLES" \
  --cycles-noseed "$CYCLES_NOSEED" --jx "$JX" "${EXTRA[@]}" "$@"
echo
echo "== listo: $OUT/summary.md"
