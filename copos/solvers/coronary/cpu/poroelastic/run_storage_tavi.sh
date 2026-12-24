#!/usr/bin/env bash
#
# Mean storage pressure and coronary transport in the closed-loop 0D model
# (PoroelasticSphere_0D, terminal compartment fed by p_ar).
#
#   S  frozen storage: forward coronary volume at two valve settings with the
#      storage term of the load frozen at the healthy mean or at the stenosis
#      mean (storage=fixed), against the full poroelastic run
#   T  TAVI: pre- and post-implantation operating points of two cohorts
#      (valve conductance and distal resistance fitted to the mean valve
#      gradient and mean aortic pressure), with the poroelastic load, the
#      proportional load, storage frozen at the healthy mean and storage frozen
#      at the mean of each run. Change of diastolic transport (aortic closure
#      to next activation) as a percentage of the pre-TAVI beat volume.
#
# Usage: copos/solvers/coronary/cpu/poroelastic/run_storage_tavi.sh [OUT]
# Environment:
#   CALIBRATION   physiological (default) or paper
#   BUILD         build directory               (default: $RODIN/build)
#   QFIT          healthy mean inflow, mL/min    (default 70.57)
#   CYCLES        cycles per run                 (default 15)
#   DT            time step [s]                  (default 2.5e-4)
#   KMOD, KSEV    valve conductance factors of the two stenoses (defaults per
#                 calibration: mean gradients of about 43 and 61 mmHg)
#   TARGETS       CSV of the TAVI operating points (default: tavi_targets.csv
#                 next to this script); block T is skipped while it holds NA.
#                 Columns: cohort, state (pre|post), grad_mmHg (cohort mean
#                 transvalvular gradient), map_mmHg (mean aortic pressure; for
#                 cohorts reporting only SBP/DBP use DBP + (SBP - DBP)/3) and,
#                 on the pre row, meas_ddia_pct (measured change of diastolic
#                 VTI as a percentage of the pre-TAVI total VTI).
#   CONTRACTILITY factor on active stress for block T (default 1; the paper
#                 calibration used 1.35)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RODIN="${RODIN:-$(git -C "$HERE" rev-parse --show-toplevel)}"
BUILD="${BUILD:-$RODIN/build}"
CALIBRATION="${CALIBRATION:-physiological}"
case "$CALIBRATION" in
  paper)         KMOD="${KMOD:-0.124}" KSEV="${KSEV:-0.05}" ;;
  physiological) KMOD="${KMOD:-0.08}"  KSEV="${KSEV:-0.05}" ;;
  *) echo "CALIBRATION must be paper or physiological"; exit 1 ;;
esac
OUT="${1:-$RODIN/results/storage_tavi_$CALIBRATION}"
QFIT="${QFIT:-70.57}"
CYCLES="${CYCLES:-15}"
DT="${DT:-2.5e-4}"
TARGETS="${TARGETS:-$HERE/tavi_targets.csv}"
CONTRACTILITY="${CONTRACTILITY:-1}"
EXE="$BUILD/copos/bin/PoroelasticSphere_0D"
[[ -x "$EXE" ]] || { echo "Build first: cmake --build $BUILD --target PoroelasticSphere_0D"; exit 1; }
mkdir -p "$OUT"
val() { tr ' ' '\n' | sed -n "s/^$1=//p" | head -1; }
COMMON=(calibration="$CALIBRATION" supply=compartment dt="$DT")

echo "== Bed fits (healthy mean inflow $QFIT mL/min), $CALIBRATION calibration"
H=$("$EXE" healthy "$CYCLES" "$OUT/healthy.csv" "${COMMON[@]}" load=poro fit="$QFIT")
RS=$(echo "$H" | val rscale)
PPH=$(echo "$H" | val pP_mean_mmHg)
RSP=$("$EXE" healthy "$CYCLES" "$OUT/fit_prop.csv" "${COMMON[@]}" load=prop fit="$QFIT" | val rscale)
echo "   rscale poroelastic $RS, proportional $RSP; healthy storage mean $PPH mmHg"
PORO=("${COMMON[@]}" load=poro rscale="$RS")
PROP=("${COMMON[@]}" load=prop rscale="$RSP")

echo "== S  frozen storage"
rm -f "$OUT/summary_storage.csv"
"$EXE" healthy "$CYCLES" "$OUT/healthy.csv" "${PORO[@]}" label=healthy \
  summary="$OUT/summary_storage.csv" >/dev/null
for k in "$KMOD" "$KSEV"; do
  F=$("$EXE" healthy "$CYCLES" "$OUT/S_full_K$k.csv" "${PORO[@]}" Kar="$k" \
    label="full_K$k" summary="$OUT/summary_storage.csv")
  PPS=$(echo "$F" | val pP_mean_mmHg)
  "$EXE" healthy "$CYCLES" "$OUT/S_fixH_K$k.csv" "${PORO[@]}" Kar="$k" storage=fixed \
    pPfix="$PPH" label="fixH_K$k" summary="$OUT/summary_storage.csv" >/dev/null
  "$EXE" healthy "$CYCLES" "$OUT/S_fixS_K$k.csv" "${PORO[@]}" Kar="$k" storage=fixed \
    pPfix="$PPS" label="fixS_K$k" summary="$OUT/summary_storage.csv" >/dev/null
  echo "   Kar x$k: gradient $(echo "$F" | val valve_grad_mmHg) mmHg, storage mean $PPS mmHg"
done
echo "KMOD,KSEV,pP_healthy_mmHg" > "$OUT/storage_setup.csv"
echo "$KMOD,$KSEV,$PPH" >> "$OUT/storage_setup.csv"

echo "== T  TAVI operating points"
if [[ ! -f "$TARGETS" ]] || grep -q "NA" "$TARGETS"; then
  echo "   $TARGETS missing or incomplete (NA): fill the cohort means and rerun."
else
  rm -f "$OUT/summary_tavi.csv"
  tail -n +2 "$TARGETS" | while IFS=, read -r cohort state grad map _; do
    lab="${cohort}_${state}"
    FIT=$("$EXE" healthy "$CYCLES" "$OUT/T_${lab}_poro.csv" "${PORO[@]}" \
      contractility="$CONTRACTILITY" target_grad="$grad" target_map="$map" \
      label="${lab}_poro" summary="$OUT/summary_tavi.csv" 2>/dev/null)
    KF=$(echo "$FIT" | val Kar_factor)
    RF=$(echo "$FIT" | val Rd_factor)
    PPS=$(echo "$FIT" | val pP_mean_mmHg)
    OP=(contractility="$CONTRACTILITY" Kar="$KF" Rd="$RF")
    "$EXE" healthy "$CYCLES" "$OUT/T_${lab}_prop.csv" "${PROP[@]}" "${OP[@]}" \
      label="${lab}_prop" summary="$OUT/summary_tavi.csv" >/dev/null
    "$EXE" healthy "$CYCLES" "$OUT/T_${lab}_fixH.csv" "${PORO[@]}" "${OP[@]}" storage=fixed \
      pPfix="$PPH" label="${lab}_fixH" summary="$OUT/summary_tavi.csv" >/dev/null
    "$EXE" healthy "$CYCLES" "$OUT/T_${lab}_fixS.csv" "${PORO[@]}" "${OP[@]}" storage=fixed \
      pPfix="$PPS" label="${lab}_fixS" summary="$OUT/summary_tavi.csv" >/dev/null
    echo "   $lab: gradient $(echo "$FIT" | val valve_grad_mmHg) mmHg, mean aortic" \
      "$(echo "$FIT" | val par_mean_mmHg) mmHg (Kar x$KF, Rd x$RF)"
  done
fi

echo "== Figures and tables"
python3 "$HERE/postprocess/plot_storage_tavi.py" "$OUT" --targets "$TARGETS"
echo "Done: $OUT"
