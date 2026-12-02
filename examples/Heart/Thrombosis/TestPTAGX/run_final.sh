#!/usr/bin/env bash
# Bateria E1-E5 sobre un conjunto de parametros (PTAGX_MODEL), cada test en
# <test>/results_<tag>, sin tocar los resultados anteriores.
#   bash run_final.sh                 # PTAGX_MODEL=final -> results_final
#   PTAGX_MODEL=fxi:0.2 bash run_final.sh E2,E3
set -u
cd "$(dirname "$0")"
export PTAGX_MODEL=${PTAGX_MODEL:-final}
TAG=${TAG:-$(echo "$PTAGX_MODEL" | tr ':.' '__')}
ONLY=${1:-E1,E2,E3,E4,E5}
JOBS=${JOBS:-2}
declare -A SCRIPT=([E1]=E1_CAT/run_E1.py [E2]=E2_Thrombodynamics/run_E2.py
  [E3]=E3_DOAC/run_E3.py [E4]=E4_PatchThreshold/run_E4.py [E5]=E5_ShearThreshold/run_E5.py)
for t in ${ONLY//,/ }; do
  s=${SCRIPT[$t]}; d=$(dirname "$s")/results_$TAG
  echo "===== $t ($PTAGX_MODEL) -> $d  $(date +%H:%M)"
  python3 "$s" --jobs "$JOBS" --out "$d" > "$(dirname "$s")/run_$TAG.log" 2>&1 \
    || echo "  $t: ERROR (ver $(dirname "$s")/run_$TAG.log)"
  [ -f "$d/verdict.md" ] && cat "$d/verdict.md"
done
echo "== listo $(date +%H:%M)"
