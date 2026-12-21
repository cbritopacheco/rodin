#!/bin/bash
# Campaña de fluido para un modelo surrogado: sólo el flujo (Carreau-Yasuda,
# pared rígida, el mismo modelo de la campaña), 20 casos que barren la presión
# de entrada, la de salida y el hematocrito, y por caso los índices del flujo
# que entran a las especies.
#
# Casos: casos_surrogado.csv (lo escribe diseno_surrogado.py; ahí están los
# rangos y la ley hematocrito -> Carreau-Yasuda). Tres factores:
#   p_in          presión media de las venas pulmonares (aurícula), 6 a 24 mmHg;
#   lv_stiffness  rigidez diastólica del ventrículo, 0.7 a 4: fija la presión
#                 del ventrículo en el llenado, la de salida de la aurícula;
#   hct           hematocrito, 25 a 55 %, por eta_zero y eta_inf.
# 4 anclas (referencia, disfunción diastólica, anemia, policitemia) y 16 puntos
# de un hipercubo latino. Con pared rígida sólo cuenta la diferencia de
# presión: las dos presiones actúan por el caudal que dejan pasar, que queda
# en el set de datos (cardiacOutput) junto a las presiones que resultaron.
#
# Por caso: CYCLES ciclos desde el reposo, el último grabado; sobre él, TAWSS,
# OSI, ECAP y RRT de la pared, tau_R y la activación E del modelo (species=1
# species_time=0: la pared que verían las especies, sin química). Si un caso
# se cae sigue desde el último ciclo guardado, hasta TRIES veces.
#
# Salidas en DIR: <caso>.csv, <caso>.xdmf (tawss, osi, ecap, rrt, activation,
# residence), <caso>_indices.csv, y
#   dataset_surrogado.csv  una fila por caso: diseño + índices + cycleDrift
#                          (cambio relativo del gasto entre los dos últimos
#                          ciclos: cuán periódico quedó);
#   resumen_surrogado.md   la tabla con el indicador principal.
# Indicador principal: activationRegion, la media en área de
#   E = 1/(1 + (TAWSS/tau_a)^n) tau_R/(tau_R + K_tau)
# sobre la pared de la orejuela. Es la fracción de esa pared que el flujo deja
# activada y el factor que multiplica a j_X en la ecuación de las especies.
#
# Variables: CASES (casos_surrogado.csv junto al script), ONLY (lista de casos,
# p. ej. "c01 c03"; todos), DIR (~/runs/surrogado), MESH
# (~/gpu/meshes/Fine15M.mesh), BIN, CYCLES (4), DT (1e-3 s: paso del flujo),
# REPLAY (10), REGION (la orejuela), TRIES (4), EXTRA (claves para el
# ejecutable, p. ej. "tolerance=1e-7").
set -uo pipefail
[ -f "$HOME/gpu/env.sh" ] && source "$HOME/gpu/env.sh"
export LC_ALL=C

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASES=${CASES:-$HERE/casos_surrogado.csv}
ONLY=${ONLY:-}
DIR=${DIR:-$HOME/runs/surrogado}
MESH=${MESH:-$HOME/gpu/meshes/Fine15M.mesh}
BIN=${BIN:-${RODIN_BIN:-$HOME/gpu/rodin/build-cuda/examples/Kokkos/Heart}/KokkosAtriumThrombosisPETSc}
CYCLES=${CYCLES:-4}
DT=${DT:-1e-3}
REPLAY=${REPLAY:-10}
REGION=${REGION:-44,188.4,-197.3,13}
TRIES=${TRIES:-4}
EXTRA=${EXTRA:-}

log() { echo "[$(date '+%d %H:%M')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -x "$BIN" ] || die "no encuentro el ejecutable $BIN"
[ -f "$MESH" ] || die "no encuentro la malla $MESH"
[ -f "$CASES" ] || die "no encuentro la tabla de casos $CASES"
CASES=$(realpath "$CASES")
grep -aq "lv_stiffness" "$BIN" || die "el ejecutable no tiene los índices de pared: recompilar"
mkdir -p "$DIR" && cd "$DIR" || die "no puedo entrar en $DIR"
# Copia de la tabla junto a los resultados, sin finales de línea de Windows.
tr -d '\r' < "$CASES" > casos.csv.tmp && mv -f casos.csv.tmp casos.csv \
  || die "no puedo leer $CASES"
CASES=$PWD/casos.csv

# Valor de la columna $2 en la fila del caso $1.
field() {
  awk -F, -v id="$1" -v col="$2" '
    NR == 1 { for (i = 1; i <= NF; ++i) if ($i == col) c = i; next }
    $1 == id { print $c }' "$CASES"
}

# Un caso: el flujo con su pared, retomado desde su punto de reinicio si cae.
run_case() {
  local name=$1
  [ -f "$name.done" ] && { log "$name: ya está"; return 0; }
  local period steps keys
  period=$(field "$name" period)
  # Un número entero de instantáneas por ciclo.
  steps=$(awk -v T="$period" -v dt="$DT" -v r="$REPLAY" \
    'BEGIN { n = int(T / (dt * r) + 0.5); print (n < 4 ? 4 : n) * r }')
  keys="fluid=CY period=$period steps=$steps p_in=$(field "$name" p_in)"
  keys="$keys lv_stiffness=$(field "$name" lv_stiffness)"
  for k in eta_zero eta_inf cy_lambda cy_n cy_a; do
    keys="$keys $k=$(field "$name" "$k")"
  done
  local try
  for try in $(seq 1 "$TRIES"); do
    local resume="" cycles=$CYCLES step=0 ran=0
    if [ -f "$name.restart" ]; then
      # El paso del punto de reinicio está en sus bytes 16 a 23.
      step=$(od -An -tu8 -j16 -N8 "$name.restart" | tr -d ' ')
      ran=$((step / steps))
      if [ "$ran" -ge 1 ]; then
        resume="restart=$name.restart"
        # Con el flujo completo falta la pared: se repite el último ciclo.
        cycles=$((ran < CYCLES ? CYCLES - ran : 1))
        [ -f "$name.csv" ] && mv -f "$name.csv" "$name.hasta$step.csv"
      fi
    fi
    if [ -n "$resume" ]; then
      log "$name: sigue desde el ciclo $ran, $cycles más (intento $try/$TRIES)"
      echo "=== sigue desde el paso $step ===" >> "$name.log"
    else
      log "$name: $keys, $CYCLES ciclos"
      : > "$name.log"
    fi
    # shellcheck disable=SC2086
    "$BIN" "$MESH" output="$name" $keys cycles=$cycles $resume region=$REGION \
      species=1 species_time=0 replay_every=$REPLAY output_every=$steps $EXTRA \
      >> "$name.log" 2>&1
    if [ -s "${name}_indices.csv" ] && grep -q "^\[indices\]" "$name.log"; then
      touch "$name.done"
      grep -E "tau_R (converged|DID NOT)" "$name.log" | tail -1 | sed 's/^/    /'
      return 0
    fi
    log "$name: cayó"; tail -3 "$name.log" | sed 's/^/    /'
  done
  return 1
}

# Cambio relativo del gasto medio entre los dos últimos ciclos del caso $1.
drift() {
  cat "$1".hasta*.csv "$1.csv" 2> /dev/null | awk -F, '
    $1 == "t" { for (i = 1; i <= NF; ++i) { if ($i == "cycle") c = i; if ($i == "qOut") q = i }; next }
    c && q { sum[$c] += $q; n[$c]++; if ($c > last) last = $c }
    END {
      if (last < 2 || !n[last - 1] || !n[last]) { print "nan"; exit }
      a = sum[last - 1] / n[last - 1]; b = sum[last] / n[last]
      d = (b - a) / (b == 0 ? 1 : b); printf "%.4g\n", d < 0 ? -d : d
    }'
}

# dataset_surrogado.csv: diseño + índices de los casos terminados.
collect() {
  local out=dataset_surrogado.csv header=""
  : > "$out.tmp"
  local id
  for id in $(awk -F, 'NR > 1 { print $1 }' "$CASES"); do
    [ -f "$id.done" ] && [ -s "${id}_indices.csv" ] || continue
    if [ -z "$header" ]; then
      # El período ya viene en el diseño: es la primera columna de los índices.
      header="$(head -1 "$CASES"),$(head -1 "${id}_indices.csv" | cut -d, -f2-),cycleDrift"
      echo "$header" > "$out.tmp"
    fi
    echo "$(awk -F, -v id="$id" '$1 == id' "$CASES"),$(sed -n 2p "${id}_indices.csv" | cut -d, -f2-),$(drift "$id")" \
      >> "$out.tmp"
  done
  mv -f "$out.tmp" "$out"
}

# resumen_surrogado.md: el indicador principal y los que lo acompañan.
summary() {
  awk -F, '
    NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i
      print "| caso | tipo | P aurícula (mmHg) | rigidez VI | Hct (%) | gasto (L/min) | " \
            "P VI llenado (mmHg) | **E orejuela** | ECAP mediana (1/Pa) | TAWSS (Pa) | " \
            "tau_R (s) | deriva |"
      print "|---|---|---|---|---|---|---|---|---|---|---|---|"; next }
    { printf "| %s | %s | %s | %s | %s | %.2f | %.1f | **%.3f** | %.3g | %.3g | %.0f%s | %s |\n",
        $col["caso"], $col["tipo"], $col["pla_mmHg"], $col["lv_stiffness"], $col["hct"],
        $col["cardiacOutput"], $col["pVentricleFilling"] / 133.322, $col["activationRegion"],
        $col["ecapMedianRegion"], $col["tawssRegion"], $col["residenceRegion"],
        ($col["residenceConverged"] == 1 ? "" : " (sin converger)"), $col["cycleDrift"] }
  ' dataset_surrogado.csv
}

ids=${ONLY:-$(awk -F, 'NR > 1 { print $1 }' "$CASES")}
total=$(echo $ids | wc -w)
[ "$total" -le 20 ] || die "la campaña es de 20 casos a lo más ($total en $CASES)"
failed=""
for id in $ids; do
  [ -n "$(field "$id" p_in)" ] || die "el caso $id no está en $CASES"
  run_case "$id" || failed="$failed $id"
  collect
done
summary | tee resumen_surrogado.md
log "dataset_surrogado.csv: $(($(wc -l < dataset_surrogado.csv) - 1)) de $total casos"
[ -z "$failed" ] || die "no terminaron:$failed (se puede relanzar: sigue donde quedó)"
