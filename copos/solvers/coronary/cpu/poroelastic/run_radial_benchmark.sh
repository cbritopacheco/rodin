#!/usr/bin/env bash
#
# Assessment of the shell reduction against the radially resolved ventricle
# (manuscript, Sec. "Assessment against the radially resolved ventricle").
#
#   P  passive inflation of an incompressible neo-Hookean sphere
#      (inner stretches 1.05, 1.15, 1.25; 16 to 128 cells)
#   H  ventricular and aortic pressure histories: closed-loop 0D runs with the
#      poroelastic load, healthy and severe aortic stenosis (KSEV)
#   F  fits: bed scale of the poroelastic load (healthy mean inflow QFIT); for
#      the proportional load, bed scale and alpha so that, under the healthy
#      histories, the mean inflow is QFIT and the share of net inflow delivered
#      during ejection equals that of the shell
#   M  radial wall, shell and proportional load under the same histories
#   C  discretization check of the radial wall: 32 vs 64 cells, dt vs dt/2
#   S  wall thickness sweep at fixed R0, histories and fits (radial and shell)
#
# Usage: copos/solvers/coronary/cpu/poroelastic/run_radial_benchmark.sh [OUT]
# Environment:
#   CALIBRATION  paper (default) or physiological. The radial reference needs a
#                strictly positive local porosity; with the physiological
#                ejection fraction the endocardial layers empty during ejection
#                and the radial wall does not reach a periodic state (the run
#                reports converged=0), so the benchmark uses the previous
#                operating point of the 3D runs (paper).
#   BUILD        build directory          (default: $RODIN/build)
#   KSEV         valve conductance factor of the severe stenosis
#                (default: 0.05, mean gradient about 60 mmHg in both calibrations)
#   QFIT         healthy mean inflow, mL/min (default 70.57)
#   CYCLES       cycles of the closed-loop 0D runs (default 15)
#   DT           time step [s]            (default 2.5e-4)
#   CELLS        radial cells             (default 64)
#   H0LIST       wall thickness factors of the sweep (default "0.9 1.0 1.05 1.1",
#                h0/R0 = 0.544, 0.604, 0.634, 0.665)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RODIN="${RODIN:-$(git -C "$HERE" rev-parse --show-toplevel)}"
BUILD="${BUILD:-$RODIN/build}"
CALIBRATION="${CALIBRATION:-paper}"
OUT="${1:-$RODIN/results/radial_benchmark_$CALIBRATION}"
KSEV="${KSEV:-0.05}"
QFIT="${QFIT:-70.57}"
CYCLES="${CYCLES:-15}"
DT="${DT:-2.5e-4}"
CELLS="${CELLS:-64}"
H0LIST="${H0LIST:-0.9 1.0 1.05 1.1}"
E0D="$BUILD/copos/bin/PoroelasticSphere_0D"
ERAD="$BUILD/copos/bin/PoroelasticWall_Radial"
for e in "$E0D" "$ERAD"; do
  [[ -x "$e" ]] || { echo "Build first: cmake --build $BUILD --target $(basename "$e")"; exit 1; }
done
mkdir -p "$OUT"
SUM="$OUT/summary_radial.csv"
PAS="$OUT/passive_inflation.csv"
rm -f "$SUM" "$PAS" "$OUT/histories.csv"
val() { tr ' ' '\n' | sed -n "s/^$1=//p" | head -1; }

echo "== P  passive inflation"
for s in 1.05 1.15 1.25; do
  for n in 16 32 64 128; do
    "$ERAD" mode=inflation stretch="$s" cells="$n" mu=1e4 summary="$PAS" >/dev/null
  done
done

echo "== H/F  histories ($CALIBRATION calibration) and bed fit"
FIT=$("$E0D" healthy "$CYCLES" "$OUT/hist_healthy.csv" calibration="$CALIBRATION" \
  supply=compartment load=poro dt="$DT" fit="$QFIT")
RS=$(echo "$FIT" | val rscale)
RA=$(echo "$FIT" | val bed_Ra)
RV=$(echo "$FIT" | val bed_Rv)
SHARE=$(echo "$FIT" | val ej_share_pct)
echo "   rscale $RS  (R_a $RA, R_v $RV Pa s/m^3); ejection share of net inflow $SHARE %"
STEN=$("$E0D" healthy "$CYCLES" "$OUT/hist_stenosis.csv" calibration="$CALIBRATION" \
  supply=compartment load=poro dt="$DT" rscale="$RS" Kar="$KSEV")
echo "   severe stenosis: mean valve gradient $(echo "$STEN" | val valve_grad_mmHg) mmHg"
{
  echo "case,rscale,bed_Ra,bed_Rv,valve_grad_mmHg,ej_share_pct,pP_mean_mmHg"
  echo "healthy,$RS,$RA,$RV,$(echo "$FIT" | val valve_grad_mmHg),$SHARE,$(echo "$FIT" | val pP_mean_mmHg)"
  echo "stenosis,$RS,$RA,$RV,$(echo "$STEN" | val valve_grad_mmHg),$(echo "$STEN" | val ej_share_pct),$(echo "$STEN" | val pP_mean_mmHg)"
} > "$OUT/histories.csv"

BED=(calibration="$CALIBRATION" bed_Ra="$RA" bed_Rv="$RV" dt="$DT")

# Proportional load: rscale_rel for the mean inflow, alpha for the ejection share.
read -r REL ALPHA < <(python3 - "$ERAD" "$OUT/hist_healthy.csv" "$QFIT" "$SHARE" "${BED[@]}" <<'EOF'
import subprocess, sys, math
exe, hist, q, share, *bed = sys.argv[1:]
q, share = float(q), float(share)
def run(rel, alpha):
    out = subprocess.run([exe, "mode=prop", f"history={hist}", f"rscale_rel={rel}",
                          f"alpha={alpha}", *bed], capture_output=True, text=True).stdout
    kv = dict(t.split("=", 1) for t in out.split() if "=" in t)
    return float(kv["Qcor_mean_mLmin"]), float(kv["ej_share_pct"])
rel, alpha = 1.0, 0.5
for it in range(30):
    qm, sh = run(rel, alpha)
    if abs(qm / q - 1) < 1e-6 and abs(sh - share) < 1e-4:
        break
    rel *= qm / q                       # Mean inflow ~ 1/resistance.
    h = 1e-3
    _, sh2 = run(rel, alpha + h)
    qm, sh = run(rel, alpha)
    alpha -= (sh - share) / ((sh2 - sh) / h)
print(f"{rel:.10g} {alpha:.10g}")
EOF
)
echo "   proportional load: rscale_rel $REL, alpha $ALPHA"
echo "rscale_rel,alpha" > "$OUT/prop_fit.csv"
echo "$REL,$ALPHA" >> "$OUT/prop_fit.csv"

# radial|shell|prop CASE LABEL [extra]
model() {
  local mode="$1" case="$2" label="$3"
  shift 3
  "$ERAD" mode="$mode" history="$OUT/hist_$case.csv" "${BED[@]}" label="$label" \
    summary="$SUM" out="$OUT/$label.csv" "$@" 2>"$OUT/$label.log" || true
  tail -n 1 "$SUM"
}

echo "== M  three models under the same histories"
for c in healthy stenosis; do
  model radial "$c" "radial_$c" cells="$CELLS"
  model shell "$c" "shell_$c"
  model prop "$c" "prop_$c" rscale_rel="$REL" alpha="$ALPHA"
done

echo "== C  discretization of the radial wall"
for c in healthy stenosis; do
  model radial "$c" "radial_${c}_cells$((CELLS / 2))" cells="$((CELLS / 2))"
  model radial "$c" "radial_${c}_dthalf" cells="$CELLS" dt="$(python3 -c "print($DT/2)")"
done

echo "== S  wall thickness sweep"
for f in $H0LIST; do
  for c in healthy stenosis; do
    model radial "$c" "radial_${c}_h0x$f" cells="$CELLS" h0="$f"
    model shell "$c" "shell_${c}_h0x$f" h0="$f"
  done
done

echo "== Figures and tables"
python3 "$HERE/postprocess/plot_radial_benchmark.py" "$OUT"
echo "Done: $OUT"
