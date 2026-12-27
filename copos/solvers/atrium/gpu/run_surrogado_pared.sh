#!/usr/bin/env bash
# Campaña del modelo surrogado con pared móvil: los 20 casos de
# casos_surrogado_pared.csv (diseno_surrogado_pared.py) repetidos sobre cada
# geometría de mallas_surrogado.txt, con KokkosAtriumThrombosisPETSc y
# wall=membrane: la pared pasiva, sin contracción, como en fibrilación.
#
# Cada caso corre CYCLES ciclos de flujo con su pared y guarda el último:
# los índices de pared (TAWSS, OSI, ECAP, RRT, E, tau_R) en <caso>_indices.csv,
# el campo final en el XDMF, y con CICLO=1 el ciclo entero en <caso>.ciclo,
# con el que después se corren especies (dosis, fármacos) sin repetir el flujo
# (clave cycle=<caso>.ciclo). No hay etapa de especies aquí (species_time=0).
#
# Si una corrida cae, se retoma desde su punto de reinicio (la pared viaja en
# el checkpoint); relanzar el script sigue donde quedó. Deja, por geometría,
# dataset_surrogado.csv y resumen_surrogado.md, y arriba los globales
# dataset_surrogado_pared.csv (la geometría en la primera columna) y
# resumen_surrogado_pared.md.
#
# Variables: DIR (resultados), MESHES (tabla de geometrías), CASES (tabla de
# casos), BIN, BUILD y JOBS (dónde y con cuántos procesos se compila el
# ejecutable si falta o es antiguo), CYCLES (5), DT (1e-3), REPLAY (10), TRIES (4), CICLO (1: guardar
# el ciclo; pesa ~25 B por vértice y por paso guardado), FSI_ITS (60000: tope
# de iteraciones del solver lineal; al cerrarse la válvula, Jacobi por vértice
# pide varios miles por paso), PC (auto), GEOMS y ONLY (correr solo esas
# geometrías o esos casos), EXTRA (claves sueltas, p. ej. "tolerance=1e-7").
#
# PC. El env.sh del instalador fija -pc_type jacobi en PETSC_OPTIONS, y con esa
# opción el ejecutable no instala su Jacobi por vértice, que es el que ve la
# rigidez de la pared en su plano. PC=vertex quita la opción; PC=jacobi deja
# las de env.sh; PC=auto (por defecto) usa el de vértice en los dos primeros
# intentos de cada caso y las de env.sh en los siguientes. El log del caso dice
# "[wall] preconditioner: Jacobi by vertex" cuando está puesto. PC=schur corre
# los dos primeros intentos con solver=schur (multimalla y un bloque propio para
# la pared) y los siguientes con el de vértice. En CPU pide seis veces menos
# iteraciones; en su GPU, compare antes unos pasos con cada uno.
set -uo pipefail
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
export LC_ALL=C

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASES=${CASES:-$HERE/casos_surrogado_pared.csv}
MESHES=${MESHES:-$HERE/mallas_surrogado.txt}
GEOMS=${GEOMS:-}
ONLY=${ONLY:-}
DIR=${DIR:-$HOME/runs/surrogado_pared}
BIN=${BIN:-${RODIN_BIN:-$HOME/gpu/rodin/build-cuda/copos/bin}/KokkosAtriumThrombosisPETSc}
BUILD=${BUILD:-$(dirname "$(dirname "$(dirname "$BIN")")")}
JOBS=${JOBS:-4}
CYCLES=${CYCLES:-5}
DT=${DT:-1e-3}
REPLAY=${REPLAY:-10}
TRIES=${TRIES:-4}
CICLO=${CICLO:-1}
FSI_ITS=${FSI_ITS:-60000}
PC=${PC:-auto}
EXTRA=${EXTRA:-}
ENV_OPTIONS=${PETSC_OPTIONS:-}
VERTEX_OPTIONS=$(echo " $ENV_OPTIONS" | sed -e 's/ -pc_type  *[^ ]*//g' -e 's/^ //')
# Claves del ejecutable que vienen de la tabla de casos.
KEYS="p_in lv_stiffness eta_zero eta_inf cy_lambda cy_n cy_a wall_a wall_af mitral_scale"
# La sístole del ventrículo 0D dura 0.6 s fijos (ventricle.inc).
MIN_PERIOD=0.65

log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

case $PC in auto|vertex|jacobi|schur) ;; *) die "PC es auto, vertex, jacobi o schur";; esac
[ -f "$CASES" ] || die "no encuentro la tabla de casos $CASES"
[ -f "$MESHES" ] || die "no encuentro la tabla de geometrías $MESHES"
mkdir -p "$DIR" && DIR=$(cd "$DIR" && pwd) || die "no puedo crear $DIR"
# El ejecutable de esta copia del código: se compila si falta o es anterior a
# la clave mitral_scale.
current() { [ -x "$BIN" ] && grep -aq "mitral_scale" "$BIN"; }
if ! current; then
  [ -f "$BUILD/CMakeCache.txt" ] || die "no encuentro $BIN ni el directorio de compilación $BUILD"
  log "compilando $(basename "$BIN") (ver $DIR/build.log)"
  cmake --build "$BUILD" -j "$JOBS" --target "$(basename "$BIN")" > "$DIR/build.log" 2>&1 \
    || die "no compila: ver $DIR/build.log"
  current || die "el ejecutable sigue sin mitral_scale: ¿está el código en la rama COPOS?"
fi
BIN=$(realpath "$BIN")
MESHDIR=$(cd "$(dirname "$MESHES")" && pwd)
# Copias de las tablas junto a los resultados, sin finales de línea de Windows;
# la de geometrías, además, sin comentarios ni líneas vacías.
tr -d '\r' < "$CASES" > "$DIR/casos.csv.tmp" && mv -f "$DIR/casos.csv.tmp" "$DIR/casos.csv" \
  || die "no puedo leer $CASES"
tr -d '\r' < "$MESHES" | awk '{ sub(/[[:space:]]*#.*/, "") } NF' \
  > "$DIR/mallas.txt.tmp" && mv -f "$DIR/mallas.txt.tmp" "$DIR/mallas.txt" \
  || die "no puedo leer $MESHES"
CASES=$DIR/casos.csv
MESHES=$DIR/mallas.txt

# Valor de la columna $2 en la fila del caso $1; nada si la columna no existe.
field() {
  awk -F, -v id="$1" -v col="$2" '
    NR == 1 { for (i = 1; i <= NF; ++i) if ($i == col) c = i; next }
    c && $1 == id { print $c }' "$CASES"
}

# Camino absoluto de la malla $1: $HOME y ~ al inicio, y relativo a la tabla.
mesh_path() {
  local m=$1
  m=${m/#\$HOME/$HOME}; m=${m/#\~/$HOME}
  case $m in /*) ;; *) m=$MESHDIR/$m;; esac
  echo "$m"
}

# Un caso sobre la geometría ya elegida (GEOM, MESH, REGION, APEX), en su carpeta.
run_case() {
  local name=$1
  [ -f "$name.done" ] && { log "$GEOM/$name: ya está"; return 0; }
  local period steps keys k
  period=$(field "$name" period)
  # Un número entero de instantáneas por ciclo.
  steps=$(awk -v T="$period" -v dt="$DT" -v r="$REPLAY" \
    'BEGIN { n = int(T / (dt * r) + 0.5); print (n < 4 ? 4 : n) * r }')
  # La membrana pide el esquema de primer orden y un fluido N o CY.
  keys="fluid=CY order=1 wall=membrane period=$period steps=$steps"
  for k in $KEYS; do
    keys="$keys $k=$(field "$name" "$k")"
  done
  [ "$APEX" = auto ] || keys="$keys wall_apex=$APEX"
  [ "$CICLO" = 1 ] && keys="$keys cycle_out=$name.ciclo"
  local try
  for try in $(seq 1 "$TRIES"); do
    local resume="" cycles=$CYCLES step=0 ran=0 tmax options=$VERTEX_OPTIONS solver=""
    if [ "$PC" = jacobi ] || { [ "$PC" = auto ] && [ "$try" -gt 2 ]; }; then
      options=$ENV_OPTIONS
    fi
    [ "$PC" = schur ] && [ "$try" -le 2 ] && solver="solver=schur"
    if [ -f "$name.restart" ]; then
      # El paso del punto de reinicio está en sus bytes 16 a 23.
      step=$(od -An -tu8 -j16 -N8 "$name.restart" | tr -d ' ')
      ran=$((step / steps))
      if [ "$ran" -ge 1 ]; then
        resume="restart=$name.restart"
        # Con el flujo completo falta la pared: se repite el último ciclo.
        cycles=$((ran < CYCLES ? CYCLES - ran : 1))
        # Del intento caído solo valen las filas hasta el punto de reinicio; si
        # esa parte ya se guardó, lo que queda se va a calcular de nuevo.
        if [ -f "$name.csv" ] && [ ! -f "$name.hasta$step.csv" ]; then
          tmax=$(awk -v s="$step" -v T="$period" -v n="$steps" \
            'BEGIN { printf "%.12g", (s + 0.5) * T / n }')
          awk -F, -v tmax="$tmax" 'NR == 1 { nf = NF; print; next }
            NF == nf && $1 <= tmax' "$name.csv" > "$name.hasta$step.csv.tmp" \
            && mv -f "$name.hasta$step.csv.tmp" "$name.hasta$step.csv"
        fi
        rm -f "$name.csv"
      fi
    fi
    if [ -n "$resume" ]; then
      log "$GEOM/$name: sigue desde el ciclo $ran, $cycles más (intento $try/$TRIES)"
      echo "=== sigue desde el paso $step ===" >> "$name.log"
    else
      log "$GEOM/$name: $keys, $CYCLES ciclos"
      : > "$name.log"
    fi
    # shellcheck disable=SC2086
    PETSC_OPTIONS=$options "$BIN" "$MESH" output="$name" max_iterations=$FSI_ITS \
      $keys $solver cycles=$cycles $resume \
      region=$REGION species=1 species_time=0 replay_every=$REPLAY output_every=$steps \
      $EXTRA >> "$name.log" 2>&1 < /dev/null
    if [ -s "${name}_indices.csv" ] && grep -q "^\[indices\]" "$name.log"; then
      touch "$name.done"
      grep -E "tau_R (converged|DID NOT)" "$name.log" | tail -1 | sed 's/^/    /'
      return 0
    fi
    log "$GEOM/$name: cayó"; tail -3 "$name.log" | sed 's/^/    /'
  done
  return 1
}

# Filas del caso $1 en orden de tiempo, con una sola cabecera y sin líneas
# cortadas: lo guardado hasta cada reinicio y después la última corrida.
rows() {
  local f
  for f in $(ls "$1".hasta*.csv 2> /dev/null | sed 's/.*\.hasta\([0-9]*\)\.csv$/\1 &/' \
      | sort -n | cut -d' ' -f2-) "$1.csv"; do
    [ -f "$f" ] && cat "$f"
  done | awk -F, 'NR == 1 { nf = NF; print; next } $1 != "t" && NF == nf'
}

# Cambio relativo del gasto medio entre los dos últimos ciclos del caso $1.
drift() {
  rows "$1" | awk -F, '
    NR == 1 { for (i = 1; i <= NF; ++i) { if ($i == "cycle") c = i; if ($i == "qOut") q = i }; next }
    c && q { sum[$c] += $q; n[$c]++; if ($c > last) last = $c }
    END {
      if (last < 2 || !n[last - 1] || !n[last]) { print "nan"; exit }
      a = sum[last - 1] / n[last - 1]; b = sum[last] / n[last]
      d = (b - a) / (b == 0 ? 1 : b); printf("%.4g\n", (d < 0 ? -d : d))
    }'
}

# Pared del caso $1 en su último ciclo: mayor desplazamiento (m) y variación
# relativa del volumen de la cavidad (el volumen latido de la pared).
wallstats() {
  rows "$1" | awk -F, '
    NR == 1 { for (i = 1; i <= NF; ++i)
      { if ($i == "cycle") c = i; if ($i == "maxDisplacement") d = i; if ($i == "cavityVolume") v = i }
      next }
    c && d && v { if ($c > last) last = $c; cyc[NR] = $c; dis[NR] = $d; vol[NR] = $v }
    END {
      if (!last) { print "nan,nan"; exit }
      for (i in cyc) if (cyc[i] == last) {
        if (dis[i] > dmax) dmax = dis[i]
        if (!n || vol[i] < vmin) vmin = vol[i]
        if (vol[i] > vmax) vmax = vol[i]
        n++
      }
      printf("%.4g,%.4g\n", dmax, (vmax > 0 ? (vmax - vmin) / vmax : 0))
    }'
}

# dataset_surrogado.csv de la geometría: diseño + índices + pared de cada caso.
collect() {
  local out=dataset_surrogado.csv header=""
  : > "$out.tmp"
  local id
  for id in $(awk -F, 'NR > 1 { print $1 }' "$CASES"); do
    [ -f "$id.done" ] && [ -s "${id}_indices.csv" ] || continue
    if [ -z "$header" ]; then
      # El período ya viene en el diseño: es la primera columna de los índices.
      header="$(head -1 "$CASES"),$(head -1 "${id}_indices.csv" | cut -d, -f2-)"
      header="$header,wallMax_m,volSwing,cycleDrift"
      echo "$header" > "$out.tmp"
    fi
    echo "$(awk -F, -v id="$id" '$1 == id' "$CASES"),$(sed -n 2p "${id}_indices.csv" | cut -d, -f2-),$(wallstats "$id"),$(drift "$id")" \
      >> "$out.tmp"
  done
  mv -f "$out.tmp" "$out"
}

# resumen_surrogado.md de la geometría: el indicador principal y su contexto.
summary() {
  awk -F, -v geom="$GEOM" '
    NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i
      print "### " geom
      print "| caso | tipo | P aurícula (mmHg) | T (s) | rigidez pared | mitral | " \
            "gasto (L/min) | **E orejuela** | ECAP mediana (1/Pa) | TAWSS (Pa) | " \
            "tau_R (s) | pared (mm) | deriva |"
      print "|---|---|---|---|---|---|---|---|---|---|---|---|---|"; next }
    { printf "| %s | %s | %s | %s | %s | %s | %.2f | **%.3f** | %.3g | %.3g | %.0f%s | %.1f | %s |\n",
        $col["caso"], $col["tipo"], $col["pla_mmHg"], $col["period"], $col["kpared"],
        $col["mitral_scale"], $col["cardiacOutput"], $col["activationRegion"],
        $col["ecapMedianRegion"], $col["tawssRegion"], $col["residenceRegion"],
        ($col["residenceConverged"] == 1 ? "" : " (sin converger)"),
        1e3 * $col["wallMax_m"], $col["cycleDrift"] }
  ' dataset_surrogado.csv
}

# Todo se comprueba antes de correr nada: los casos, y cada fila de geometrías.
ids=${ONLY:-$(awk -F, 'NR > 1 { print $1 }' "$CASES")}
total=$(echo $ids | wc -w)
[ "$total" -ge 1 ] || die "no hay casos en $CASES"
[ "$total" -le 20 ] || die "la campaña es de 20 casos a lo más por geometría ($total en $CASES)"
for id in $ids; do
  for k in period $KEYS; do
    [ -n "$(field "$id" "$k")" ] || die "al caso $id le falta $k en la tabla de casos"
  done
  awk -v T="$(field "$id" period)" -v m="$MIN_PERIOD" 'BEGIN { exit !(T >= m) }' \
    || die "caso $id: el período $(field "$id" period) s es menor que $MIN_PERIOD s"
done
chosen=0
while read -r GEOM MESH REGION APEX _ <&3; do
  [ -z "$GEOMS" ] || case " $GEOMS " in *" $GEOM "*) ;; *) continue;; esac
  [ -n "$REGION" ] && [ -n "$APEX" ] || die "$GEOM: faltan region o wall_apex en la tabla"
  [ -f "$(mesh_path "$MESH")" ] || die "$GEOM: no encuentro la malla $(mesh_path "$MESH")"
  chosen=$((chosen + 1))
done 3< "$MESHES"
[ "$chosen" -ge 1 ] || die "ninguna geometría de la tabla coincide (GEOMS=$GEOMS)"

failed=""
while read -r GEOM MESH REGION APEX _ <&3; do
  [ -z "$GEOMS" ] || case " $GEOMS " in *" $GEOM "*) ;; *) continue;; esac
  MESH=$(mesh_path "$MESH")
  mkdir -p "$DIR/$GEOM" && cd "$DIR/$GEOM" || die "no puedo entrar en $DIR/$GEOM"
  log "geometría $GEOM: $MESH"
  for id in $ids; do
    run_case "$id" || failed="$failed $GEOM/$id"
    collect
  done
  summary | tee resumen_surrogado.md
done 3< "$MESHES"

# Los globales, de todas las geometrías que tienen resultados: el dataset con
# la geometría delante del diseño y de los índices, y los resúmenes seguidos.
cat "$DIR"/*/resumen_surrogado.md > "$DIR/resumen_surrogado_pared.md"
awk 'FNR == 1 { n = split(FILENAME, p, "/"); g = p[n - 1]
       if (!done++) print "geometria," $0; next }
     { print g "," $0 }' "$DIR"/*/dataset_surrogado.csv > "$DIR/dataset_surrogado_pared.csv"
log "dataset_surrogado_pared.csv: $(($(wc -l < "$DIR/dataset_surrogado_pared.csv") - 1)) corridas"
[ -z "$failed" ] || die "no terminaron:$failed (se puede relanzar: sigue donde quedó)"
