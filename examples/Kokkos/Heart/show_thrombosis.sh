#!/bin/bash
# Resultados de las corridas de AtriumThrombosis: tabla (summary.md) y figuras
# con una página (figs/index.html) que las junta.
#
# Uso:  bash show_thrombosis.sh [DIR]          (por omisión ~/runs/v22_fine)
# Abrir: xdg-open DIR/figs/index.html, o copiar DIR/figs a otra máquina.
#
# Variables: OUT (figs), REGION (la orejuela, x,y,z,r), DOSES, RHYTHMS,
# PY (~/venv-post/bin/python si existe; si no, python3). Necesita matplotlib,
# numpy y h5py (sin h5py falta sólo la figura de la pared).
set -uo pipefail
DIR=${1:-${DIR:-$HOME/runs/v22_fine}}
OUT=${OUT:-figs}
REGION=${REGION:-44,188.4,-197.3,13}
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PY:-$HOME/venv-post/bin/python}
[ -x "$PY" ] || PY=python3

die() { echo "ERROR: $*" >&2; exit 1; }
ls "$DIR"/ptagx_*_species.csv > /dev/null 2>&1 || die "no hay corridas de especies en $DIR"
"$PY" -c "import matplotlib, numpy" 2>/dev/null \
  || die "falta matplotlib: $PY -m pip install matplotlib numpy h5py"

args=(--dir "$DIR")
[ -n "${DOSES:-}" ] && args+=(--doses "$DOSES")
[ -n "${RHYTHMS:-}" ] && args+=(--rhythms "$RHYTHMS")
"$PY" "$HERE/thrombosis_summary.py" "${args[@]}" > "$DIR/summary.md" \
  || die "thrombosis_summary.py falló"
cat "$DIR/summary.md"
echo
"$PY" "$HERE/plot_thrombosis.py" --dir "$DIR" --out "$OUT" --region "$REGION" \
  || die "plot_thrombosis.py falló"
# La pared va aparte: lee los campos 3D y es lo único que puede faltar.
if ! "$PY" "$HERE/plot_thrombosis.py" --dir "$DIR" --out "$OUT" --region "$REGION" \
  --only-wall 2> "$DIR/$OUT/pared.log"; then
  echo "  la figura de la pared falló (ver $DIR/$OUT/pared.log)"
fi
echo "  abrir: $DIR/$OUT/index.html"
