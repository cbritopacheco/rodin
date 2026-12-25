#!/usr/bin/env bash
#
# 0D study of the reduced poroelastic left ventricle (PoroelasticSphere_0D):
# the model and parameters of the coronary FSI runs, with the resolved artery
# replaced by its terminal compartment (supply=compartment) or by a prescribed
# coronary inflow wave (supply=wave).
#
#   A  anatomy of one healthy beat
#   B  prescribed resting-LCA inflow wave at four mean flows
#   C  predicted inflow: poroelastic load vs load proportional to p_v,
#      healthy and severe aortic stenosis
#   D  one change at a time on the same coronary bed: valve stenosis grades,
#      afterload, blood viscosity, hypertrophy, contractility, venous pressure
#
# The bed resistance of each load law is fitted once so that the healthy mean
# inflow is QFIT (the healthy 3D mean inflow), then kept for every other case.
#
# Usage: copos/solvers/coronary/cpu/poroelastic/run_0d_study.sh [OUT]
#   OUT     output directory  (default: $RODIN/results/poroelastic_0d for the
#           paper calibration, ..._0d_<calibration> otherwise)
# Environment:
#   CALIBRATION  healthy baseline: paper (default; previous parameters of the
#           FSI runs, EF 23 %) or physiological (current parameters of the FSI
#           drivers, SV 70 mL, EF 60 %, 120/80 mmHg). The valve stenosis grades
#           are set per calibration to mean gradients of about 20, 40 and
#           60 mmHg.
#   BUILD   build directory            (default: $RODIN/build)
#   CYCLES  cardiac cycles per case    (default: 20; the last one is analysed)
#   QFIT    healthy mean inflow, mL/min (default: 70.57)
#   WAVE    CSV (t [s], Q) of a recorded coronary wave for block B
#           (default: built-in resting LCA template)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RODIN="${RODIN:-$(git -C "$HERE" rev-parse --show-toplevel)}"
BUILD="${BUILD:-$RODIN/build}"
CALIBRATION="${CALIBRATION:-paper}"
case "$CALIBRATION" in
  paper)         KMILD=0.5 KMOD=0.124 KSEV=0.05; DEFOUT="$RODIN/results/poroelastic_0d" ;;
  physiological) KMILD=0.2 KMOD=0.08  KSEV=0.05; DEFOUT="$RODIN/results/poroelastic_0d_physiological" ;;
  *) echo "CALIBRATION must be paper or physiological"; exit 1 ;;
esac
OUT="${1:-$DEFOUT}"
CYCLES="${CYCLES:-20}"
QFIT="${QFIT:-70.57}"
EXE="$BUILD/copos/bin/PoroelasticSphere_0D"

[[ -x "$EXE" ]] || { echo "Build the target first: cmake --build $BUILD --target PoroelasticSphere_0D"; exit 1; }
mkdir -p "$OUT"
SUMMARY="$OUT/summary.csv"
rm -f "$SUMMARY"

# run LABEL SCENARIO [key=value ...]
run() {
  local label="$1" scenario="$2"
  shift 2
  "$EXE" "$scenario" "$CYCLES" "$OUT/$label.csv" label="$label" summary="$SUMMARY" \
    calibration="$CALIBRATION" "$@"
}
rscale_of() { sed -n 's/.*rscale=\([0-9.eE+-]*\).*/\1/p'; }

echo "== Calibration: $CALIBRATION"
echo "== Fit of the bed resistance (healthy mean inflow $QFIT mL/min)"
RS_PORO=$("$EXE" healthy "$CYCLES" "$OUT/fit_poro.csv" calibration="$CALIBRATION" \
  supply=compartment load=poro fit="$QFIT" | rscale_of)
RS_PROP=$("$EXE" healthy "$CYCLES" "$OUT/fit_prop.csv" calibration="$CALIBRATION" \
  supply=compartment load=prop fit="$QFIT" | rscale_of)
echo "   rscale: poroelastic load $RS_PORO, proportional load $RS_PROP"
PORO=(supply=compartment load=poro rscale="$RS_PORO")
PROP=(supply=compartment load=prop rscale="$RS_PROP")

echo "== A  healthy beat"
run A_healthy healthy "${PORO[@]}"

echo "== B  prescribed coronary inflow wave (mean flow x0.5, x1, x2, x4)"
WAVEOPT=()
[[ -n "${WAVE:-}" ]] && WAVEOPT=(wave="$WAVE")
for f in 0.5 1 2 4; do
  q=$(awk -v a="$QFIT" -v b="$f" 'BEGIN { printf "%.4f", a * b }')
  run "B_wave_x$f" healthy supply=wave qmean="$q" "${WAVEOPT[@]}"
done

echo "== C  predicted inflow under the two load laws"
run C_poro_healthy healthy "${PORO[@]}"
run C_prop_healthy healthy "${PROP[@]}"
run C_poro_stenosis healthy "${PORO[@]}" Kar="$KSEV"
run C_prop_stenosis healthy "${PROP[@]}" Kar="$KSEV"

echo "== D  one change at a time (poroelastic load, same bed)"
run D_stenosis_mild     healthy "${PORO[@]}" Kar="$KMILD"
run D_stenosis_moderate healthy "${PORO[@]}" Kar="$KMOD"
run D_stenosis_severe   healthy "${PORO[@]}" Kar="$KSEV"
run D_afterload_high    healthy "${PORO[@]}" Rd=1.5
run D_afterload_low     healthy "${PORO[@]}" Rd=0.6
run D_viscosity_high    healthy "${PORO[@]}" viscosity=1.6
run D_viscosity_low     healthy "${PORO[@]}" viscosity=0.7
run D_hypertrophy       lvh     "${PORO[@]}"
run D_contractility_low healthy "${PORO[@]}" contractility=0.7
run D_venous_pressure   healthy "${PORO[@]}" psv=3000

echo "== Figures and table"
python3 "$HERE/postprocess/plot_0d_study.py" "$OUT"
echo "Done: $OUT (time series <label>.csv, last-cycle metrics summary.csv, figures)"
