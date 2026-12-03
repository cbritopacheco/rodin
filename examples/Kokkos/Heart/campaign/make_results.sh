#!/bin/bash
# Todas las figuras de resultados del artículo, en PDF vectorial y PNG, en $OUT:
#   atrium_post.py     (corridas pareadas prod_*): material, ondas del ciclo, energía, cortes
#                      de |u| y tasa de corte, orejuela (tasa de corte, estasis, viscosidad
#                      efectiva), estasis, criterio Q en 3D, esfuerzo elástico, pared (TAWSS,
#                      OSI, ECAP) y deriva de la estructura;
#   atrium_results.py  efecto de cada ingrediente reológico con IC 95 % (figura central) y,
#                      con los trazadores (trc_*), recambio y edad de la orejuela, esfuerzo
#                      que carga la sangre y cuasi-equilibrio de la agregación.
# Variables: DIR ($HOME/runs/fa), OUT (figs_paper), LANG_ (en|es), USETEX (0|1),
# PY ($HOME/venv-post/bin/python).
set -uo pipefail
DIR=${DIR:-$HOME/runs/fa}
OUT=${OUT:-figs_paper}
LANG_=${LANG_:-en}
PY=${PY:-$HOME/venv-post/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
TEX=""; [ "${USETEX:-0}" = 1 ] && TEX="--usetex"
cd "$DIR" || exit 1
log() { echo "[$(date '+%d %H:%M')] $*"; }
log "atrium_post.py (corridas pareadas)"
# shellcheck disable=SC2086
"$PY" "$HERE/atrium_post.py" --what material,waveforms,energy,slices,laa,stasis,q3d,elastic,wall \
  --out "$OUT" $TEX 2>&1 | tee "$OUT.post.log" || log "atrium_post.py falló (ver $OUT.post.log)"
log "atrium_results.py (efectos y trazadores)"
# shellcheck disable=SC2086
"$PY" "$HERE/atrium_results.py" --out "$OUT" --lang "$LANG_" $TEX 2>&1 | tee "$OUT.results.log" \
  || log "atrium_results.py falló (ver $OUT.results.log)"
log "listo: $DIR/$OUT ($(ls "$OUT"/*.pdf 2>/dev/null | wc -l) figuras)"
