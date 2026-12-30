#!/usr/bin/env bash
# Campaña de la capa de pared resuelta (layer=column) con niveles de plasma
# clínicos: los 10 casos de casos_plasma.csv sobre cada aurícula, en la GPU.
#
# Cada aurícula corre UNA vez el flujo (pared de membrana, Carreau-Yasuda, 5
# ciclos) y guarda su último ciclo con cycle_out; los 10 casos de plasma lo
# replican con cycle=, así que cuestan solo la química. Son 4 flujos y 40
# corridas de especies en vez de 40 flujos.
#
# Los casos barren lo que se mide en una analítica: protrombina (factor II),
# antitrombina y fibrinógeno. p0 es el aporte no tratado P_s, del que sale el
# plasma P_0 = (1 - w) P_s y que normaliza B; a0 entra en el cierre
# A = A_0 - P_0 + P + T, así que p0 y a0 no son independientes; g0 es G_0.
#
# La capa de pared es la columna 1D resuelta del artículo: niveles de
# cuadratura entre la pared y la traza en el volumen, difusión normal
# implícita, la dosis j_X E en s = 0 y la regulación en [0, delta].
#
# Uso, desde esta carpeta, en el PC de la 5090:
#   nohup ./lanzar_capa_columna.sh > ~/capa_columna.out 2>&1 &
# Relanzar la misma orden sigue donde quedó (cada corrida deja su .done).
#
# Variables (delante de la orden):
#   CLINICA carpeta de la campaña clínica anterior, de donde salen la tabla de
#           mallas y las orejuelas ($HOME/campana_clinica);
#   MALLAS  carpeta de las mallas ($HOME/gpu/meshes);
#   DIR     resultados ($HOME/runs/capa_columna);
#   BUILD   build de CUDA ($HOME/gpu/rodin_schur/build-cuda);
#   SOLVER  solver lineal del flujo: schur o jacobi (schur);
#   GEOMS   solo esas aurículas, p. ej. GEOMS="fine15m atrium_tcs4_11";
#   ONLY    solo esos casos, p. ej. ONLY="c01 c04";
#   CYCLES  ciclos del flujo (5);   BLOOD  segundos de sangre por caso (600);
#   LAYER   column (la del artículo), film (la de las campañas anteriores);
#   PRUEBA=0  sigue con las demás aurículas aunque falle el primer caso de una;
#   SIN_COMPILAR=1  no recompila el ejecutable.
set -uo pipefail
export LC_ALL=C
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
G=${DIR_GPU:-$HOME/gpu}
[ -f "$G/env.sh" ] && source "$G/env.sh"
CLINICA=${CLINICA:-$HOME/campana_clinica}
MALLAS=${MALLAS:-$G/meshes}
DIR=${DIR:-$HOME/runs/capa_columna}
BUILD=${BUILD:-$G/rodin_schur/build-cuda}
BIN=${BIN:-$BUILD/copos/bin/KokkosAtriumThrombosisPETSc}
SOLVER=${SOLVER:-schur}
ITS=${ITS:-60000}
GEOMS=${GEOMS:-}
ONLY=${ONLY:-}
CYCLES=${CYCLES:-5}
BLOOD=${BLOOD:-600}
LAYER=${LAYER:-column}
PRUEBA=${PRUEBA:-1}
log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -d "$CLINICA/orejuelas" ] \
  || die "no encuentro $CLINICA/orejuelas (pon CLINICA=/carpeta/de/la/campana_clinica delante)"
[ -f "$CLINICA/mallas_surrogado_clinico.txt" ] \
  || die "no encuentro $CLINICA/mallas_surrogado_clinico.txt"
mkdir -p "$DIR/orejuelas" || die "no puedo crear $DIR"
cp -f "$CLINICA"/orejuelas/*.orejuela.xyz "$DIR/orejuelas/" || die "no pude copiar las orejuelas"
TABLA=$DIR/mallas.txt
sed -e "s#@MALLAS@#$MALLAS#" -e "s#@OREJUELAS@#$DIR/orejuelas#" \
  "$CLINICA/mallas_surrogado_clinico.txt" > "$TABLA"

# El ejecutable con la capa resuelta.
if [ -z "${SIN_COMPILAR:-}" ]; then
  FUENTE=${FUENTE:-$(dirname "$BUILD")/copos/solvers/atrium/gpu}
  grep -q "layer=column" "$FUENTE/AtriumThrombosis.cpp" 2> /dev/null \
    || die "el código de $FUENTE no tiene la capa resuelta: actualiza la rama COPOS (o pon SIN_COMPILAR=1)"
  pgrep -f '^[^ ]*/KokkosAtriumThrombosisPETSc ' > /dev/null \
    && die "hay otra corrida de la aurícula en marcha: espera a que termine o pon SIN_COMPILAR=1"
  log "compilando (ver $DIR/compilar.log)"
  cmake --build "$BUILD" -j 4 --target KokkosAtriumThrombosisPETSc > "$DIR/compilar.log" 2>&1 \
    || { grep -a -m5 -i error "$DIR/compilar.log"; die "no compila"; }
fi
[ -x "$BIN" ] || die "no encuentro el ejecutable $BIN"
cp -f "$HERE/casos_plasma.csv" "$DIR/casos_plasma.csv"

# El cierre de la antitrombina es A = A_0 - P_0 + P + T, así que a0 >= p0 o el
# programa se niega; se comprueba aquí y no después de horas de flujo.
awk -F, 'NR>1 && $1 !~ /^#/ && $1 != "" && $4+0 < $3+0 {print $1; bad=1} END{exit bad}' \
  "$HERE/casos_plasma.csv" > "$DIR/casos_malos.txt" \
  || die "casos con a0 < p0 (el cierre de la antitrombina los prohíbe): $(tr '\n' ' ' < "$DIR/casos_malos.txt")"
rm -f "$DIR/casos_malos.txt"

ncasos=$(($(wc -l < "$HERE/casos_plasma.csv") - 1))
[ -z "$ONLY" ] || ncasos=$(echo $ONLY | wc -w)
log "capa: $LAYER; $ncasos casos de plasma por aurícula, $BLOOD s de sangre cada uno"

# No hay prueba corta posible antes del flujo: la etapa de especies necesita
# un ciclo completo grabado. En su lugar, el PRIMER caso de cada aurícula es
# la prueba: si falla, la campaña se detiene en vez de gastar horas en las
# demás (PRUEBA=0 la deja seguir con las otras geometrias).

case $SOLVER in schur|jacobi) ;; *) die "SOLVER es schur o jacobi";; esac
log "empieza la campaña; resultados en $DIR"
estado=0
while read -r geom malla region apex _; do
  case $geom in ''|\#*) continue;; esac
  [ -z "$GEOMS" ] || case " $GEOMS " in *" $geom "*) ;; *) continue;; esac
  [ -f "$malla" ] || { log "$geom: no encuentro $malla, lo salto"; estado=1; continue; }
  carpeta=$DIR/$geom
  mkdir -p "$carpeta" || die "no puedo crear $carpeta"
  keys="wall_apex=$apex"; [ "$apex" = auto ] && keys=""
  ciclo=$carpeta/ciclo.bin

  # 1. El flujo de la aurícula, una vez, guardando su último ciclo.
  if [ ! -f "$carpeta/flujo.done" ]; then
    log "$geom: flujo de $CYCLES ciclos (una sola vez)"
    ( cd "$carpeta" && "$BIN" "$malla" output=flujo fluid=CY order=1 wall=membrane \
        region_file="$region" $keys solver="$SOLVER" max_iterations="$ITS" \
        cycles="$CYCLES" species=0 \
        cycle_out="$ciclo" > flujo.log 2>&1 < /dev/null )
    if [ -s "$ciclo" ]; then
      touch "$carpeta/flujo.done"
      log "$geom: flujo listo ($(du -h "$ciclo" | cut -f1) de ciclo guardado)"
    else
      tail -5 "$carpeta/flujo.log" | cut -c1-300
      log "$geom: el flujo falló (ver $carpeta/flujo.log); salto sus casos"
      estado=1
      continue
    fi
  fi

  # 2. Los casos de plasma sobre ese mismo ciclo. El primero hace de prueba.
  primero=1
  while IFS=, read -r caso tipo p0 a0 g0 _; do
    case $caso in caso|''|\#*) continue;; esac
    [ -z "$ONLY" ] || case " $ONLY " in *" $caso "*) ;; *) continue;; esac
    [ -f "$carpeta/$caso.done" ] && { log "$geom/$caso: ya estaba"; continue; }
    log "$geom/$caso ($tipo): p0=$p0 a0=$a0 g0=$g0"
    ( cd "$carpeta" && "$BIN" "$malla" output="$caso" fluid=CY order=1 wall=membrane \
        region_file="$region" $keys cycle="$ciclo" layer="$LAYER" \
        p0="$p0" a0="$a0" g0="$g0" species_time="$BLOOD" \
        > "$caso.log" 2>&1 < /dev/null )
    if grep -aq "^\[species\] .* s of blood in" "$carpeta/$caso.log"; then
      if [ "$primero" = 1 ]; then
        grep -a -m3 "^\[species\] \($LAYER on\|[0-9]* levels\)" "$carpeta/$caso.log" \
          | while read -r l; do log "$geom: $l"; done
      fi
      primero=0
      touch "$carpeta/$caso.done"
      rm -f "$carpeta/$caso"*.h5 "$carpeta/$caso"*.xdmf
    else
      tail -5 "$carpeta/$caso.log" | cut -c1-300
      log "$geom/$caso: falló (ver $carpeta/$caso.log)"
      estado=1
      if [ "$primero" = 1 ] && [ "$PRUEBA" = 1 ]; then
        die "$geom/$caso era el primer caso de esta aurícula: paro aquí para no gastar horas. Mira $carpeta/$caso.log; relanza esta misma orden cuando esté resuelto (lo hecho no se repite), o pon PRUEBA=0 para seguir con las demás."
      fi
      primero=0
    fi
  done < "$HERE/casos_plasma.csv"
done < "$TABLA"

# 3. La tabla final: la última fila de cada caso, con sus niveles de plasma.
RES=$DIR/capa_columna.csv
{
  echo "geometria,caso,tipo,protrombina_pct,antitrombina_pct,fibrinogeno_g_L,$(head -1 \
    "$(ls "$DIR"/*/c*_species.csv 2> /dev/null | head -1)" 2> /dev/null || echo seconds)"
  while read -r geom _ _ _ _; do
    case $geom in ''|\#*) continue;; esac
    while IFS=, read -r caso tipo p0 a0 g0 pp ap gp; do
      case $caso in caso|''|\#*) continue;; esac
      f=$DIR/$geom/${caso}_species.csv
      [ -s "$f" ] || continue
      echo "$geom,$caso,$tipo,$pp,$ap,$gp,$(tail -1 "$f")"
    done < "$HERE/casos_plasma.csv"
  done < "$TABLA"
} > "$RES" 2> /dev/null
log "tabla final: $RES ($(($(wc -l < "$RES") - 1)) corridas)"
log "fin (estado $estado)"
exit $estado
