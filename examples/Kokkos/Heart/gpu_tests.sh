#!/bin/bash
# Pone al día el PC de la GPU con model/AtriumKokkos y comprueba PTAGX-c v2.4:
#
#   1. trae la rama a ~/gpu/rodin (la copia de install_rodin_gpu.sh);
#   2. compila y corre los 9 tests de CPU (segundos, sin GPU);
#   3. compila el solver, la prueba de especies con Kokkos y el remallador;
#   4. corre la prueba de especies en la GPU (TestPTAGXSpeciesKokkos) y las
#      del FSI: los kernels en la GPU (TestAtriumFSIKernels) y la pared contra
#      atriumShell (TestAtriumShell, si está WALL).
#
# Si algo falla se detiene ahí. No corre el atrio: eso es run_fa_fine.sh.
#
# Uso:  bash gpu_tests.sh
# Variables: PREFIX (~/gpu), BRANCH (model/AtriumKokkos), PULL (1; 0 no toca
# el código), JOBS (núcleos), WALL (malla de la pared del FSI,
# ~/gpu/meshes/AtriumShell_Wedges_1mm.mesh).
set -uo pipefail
PREFIX=${PREFIX:-$HOME/gpu}
SRC=${SRC:-$PREFIX/rodin}
BUILD=${BUILD:-$SRC/build-cuda}
BRANCH=${BRANCH:-model/AtriumKokkos}
PULL=${PULL:-1}
JOBS=${JOBS:-$(nproc)}
WALL=${WALL:-$PREFIX/meshes/AtriumShell_Wedges_1mm.mesh}

say() { echo; echo "=====[ $* ]====="; }
die() { echo "ERROR: $*" >&2; exit 1; }

[ -f "$PREFIX/env.sh" ] && source "$PREFIX/env.sh"
[ -d "$SRC/.git" ] || die "no encuentro $SRC (instalar con install_rodin_gpu.sh)"

# ----------------------------------------------------------- 1. el código
say "1/4  código"
if [ "$PULL" = 1 ]; then
  [ -z "$(git -C "$SRC" status --porcelain --untracked-files=no)" ] \
    || die "$SRC tiene cambios sin commit; guárdalos o corre con PULL=0"
  git -C "$SRC" fetch origin "$BRANCH" || die "no pude traer $BRANCH"
  git -C "$SRC" checkout --detach FETCH_HEAD || die "no pude pasar a $BRANCH"
fi
echo "  $(git -C "$SRC" log -1 --format='%h %s' | cut -c1-90)"
HEART=$SRC/examples/Kokkos/Heart
[ -f "$HEART/test_v24.cpp" ] || die "el código no es el de la v2.4"

# ------------------------------------------------------- 2. tests de CPU
say "2/4  tests de CPU"
for t in owens formulation chem film mesh residence distal e1 v24; do
  g++ -O2 -std=c++17 -Wall -I"$HEART" -o "/tmp/rodin_test_$t" "$HEART/test_$t.cpp" \
    || die "test_$t no compila"
  out=$("/tmp/rodin_test_$t")
  status=$?
  if [ "$t" = e1 ]; then echo "$out" | sed 's/^/  /'; fi
  printf '  %-12s %s\n' "$t" "$(echo "$out" | tail -1)"
  [ $status -eq 0 ] && echo "$out" | tail -1 | grep -q "all checks passed" \
    || { echo "$out" | sed 's/^/    /'; die "test_$t FALLÓ"; }
done

# ------------------------------------------------------------ 3. compilar
say "3/4  compilando"
command -v nvcc > /dev/null 2>&1 \
  || die "no encuentro nvcc: carga $PREFIX/env.sh o agrega CUDA/bin al PATH"
cmake --build "$BUILD" -j "$JOBS" \
  --target KokkosAtriumThrombosisPETSc KokkosAtriumRheologyPETSc TestPTAGXSpeciesKokkos \
  TestAtriumFSIKernels TestAtriumShell \
  || die "no compila (ver arriba)"
BIN=$BUILD/examples/Kokkos/Heart/KokkosAtriumThrombosisPETSc
grep -aq "kd_iia" "$BIN" || die "el ejecutable no es el de la v2.4"
if cmake --build "$BUILD" -j "$JOBS" --target KokkosAtriumRemesh > /tmp/remesh_build.log 2>&1; then
  echo "  remallador: ok"
else
  echo "  remallador: no compiló (¿sin MMG?); run_fa_fine.sh necesita una malla fina ya hecha"
fi

# ------------------------------------------------- 4. especies en la GPU
say "4/4  prueba de especies con Kokkos en la GPU"
nvidia-smi --query-gpu=name,memory.used,memory.total --format=csv,noheader | sed 's/^/  /'
"$BUILD/examples/Kokkos/Heart/TestPTAGXSpeciesKokkos" 2>&1 | sed 's/^/  /'
[ "${PIPESTATUS[0]}" -eq 0 ] || die "la prueba de especies en la GPU falló"
echo
"$BUILD/examples/Kokkos/Heart/TestAtriumFSIKernels" 2>&1 | grep -v "^ *$" | sed 's/^/  /'
[ "${PIPESTATUS[0]}" -eq 0 ] || die "los kernels del FSI fallaron"
if [ -f "$WALL" ]; then
  echo
  SHELL_QUICK=1 "$BUILD/examples/Kokkos/Heart/TestAtriumShell" "$WALL" 2>&1 | sed 's/^/  /'
  [ "${PIPESTATUS[0]}" -eq 0 ] || die "la pared del FSI falló"
else
  echo "  sin $WALL: no pruebo la pared del FSI (run_fsi.sh la necesita)"
fi

say "todo pasa"
echo "  solver: $BIN"
echo "  siguiente: nohup bash $HEART/run_fa_fine.sh > ~/fa_fine.log 2>&1 &"
