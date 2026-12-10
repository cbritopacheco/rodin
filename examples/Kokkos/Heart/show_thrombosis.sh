#!/bin/bash
# Resultados de las corridas FA de AtriumThrombosis, listos para presentar:
#
#   summary.md            la tabla por dosis (thrombosis_summary.py);
#   figs/                 series, respuesta a la dosis, pared, e index.html
#                         que junta todo (plot_thrombosis.py);
#   render/               renders 3D en 4K por dosis (orejuela y atrio), dos
#                         láminas 16:9 con todas las dosis y un video de la
#                         evolución (render_atrium.py).
#
# Uso:  bash show_thrombosis.sh [DIR]          (por omisión ~/runs/v22_fine)
# Abrir: DIR/figs/index.html y DIR/render/.
#
# Variables: RHYTHM (FA), REGION (la orejuela, x,y,z,r), SIZE (3840x2160),
# MOVIE (auto: la menor dosis que enciende; una dosis; o no), LIGHT (1: fondo
# claro, para imprimir), RENDER (1; 0 sin 3D), PY (~/venv-post/bin/python si
# existe; si no, python3). Paquetes: matplotlib numpy h5py pyvista
# imageio-ffmpeg.
set -uo pipefail
DIR=${1:-${DIR:-$HOME/runs/v22_fine}}
RHYTHM=${RHYTHM:-FA}
REGION=${REGION:-44,188.4,-197.3,13}
SIZE=${SIZE:-3840x2160}
MOVIE=${MOVIE:-auto}
RENDER=${RENDER:-1}
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PY:-$HOME/venv-post/bin/python}
[ -x "$PY" ] || PY=python3

die() { echo "ERROR: $*" >&2; exit 1; }
ls "$DIR"/ptagx_"$RHYTHM"_*_species.csv > /dev/null 2>&1 \
  || die "no hay corridas $RHYTHM en $DIR"
"$PY" -c "import matplotlib, numpy, h5py" 2>/dev/null \
  || die "faltan paquetes: $PY -m pip install matplotlib numpy h5py pyvista imageio-ffmpeg"

# ------------------------------------------------------------- tabla
"$PY" "$HERE/thrombosis_summary.py" --dir "$DIR" --rhythms "$RHYTHM" > "$DIR/summary.md" \
  || die "thrombosis_summary.py falló"
cat "$DIR/summary.md"
echo

# --------------------------------------------------------- figuras 2D
"$PY" "$HERE/plot_thrombosis.py" --dir "$DIR" --rhythms "$RHYTHM" --region "$REGION" \
  || die "plot_thrombosis.py falló"
"$PY" "$HERE/plot_thrombosis.py" --dir "$DIR" --rhythms "$RHYTHM" --region "$REGION" \
  --only-wall 2> "$DIR/figs/pared.log" \
  || echo "  la figura de la pared falló (ver $DIR/figs/pared.log)"

# ------------------------------------------------------------ 3D
[ "$RENDER" = 1 ] || exit 0
"$PY" -c "import pyvista" 2>/dev/null || {
  echo "  sin pyvista no hay renders 3D: $PY -m pip install pyvista imageio-ffmpeg"
  exit 0
}
args=(--dir "$DIR" --rhythm "$RHYTHM" --region "$REGION" --size "$SIZE" --movie "$MOVIE")
[ "${LIGHT:-0}" = 1 ] && args+=(--light)
# Sin pantalla: EGL con la GPU NVIDIA (rápido); si no, una pantalla virtual.
launch=("$PY")
if [ -z "${DISPLAY:-}" ]; then
  if command -v nvidia-smi > /dev/null 2>&1; then
    export VTK_DEFAULT_OPENGL_WINDOW=vtkEGLRenderWindow
  elif command -v xvfb-run > /dev/null 2>&1; then
    launch=(xvfb-run -a -s "-screen 0 ${SIZE}x24" "$PY")
  fi
fi
"${launch[@]}" "$HERE/render_atrium.py" "${args[@]}" 2> "$DIR/render.log" || {
  tail -5 "$DIR/render.log"
  die "render_atrium.py falló (todo el error en $DIR/render.log)"
}
echo
echo "  figuras: $DIR/figs/index.html"
echo "  3D:      $DIR/render/"
