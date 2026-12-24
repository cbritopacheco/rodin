#!/usr/bin/env bash
# =============================================================================
#  check_sources.sh -- what the Release build does not say about the driver:
#
#    1  unused code: variables, functions and types the compiler finds unused.
#    2  a driver with the assertions of Rodin on (ASSERT_EXE of run_protocol.sh),
#       against the libraries of the Release build. Misuse of the form language,
#       such as one Integral over trials of two fields, only aborts there.
#
#     bash check_sources.sh <build directory (Ninja)> <output executable>
#
#  The exit status is 0 when nothing is unused and the driver is built.
# =============================================================================
set -u
if [[ $# -ne 2 ]]; then
  sed -n '3,12p' "$0"
  exit 2
fi
NAME=ArterialLesion3D_viscous_logarithmic_implicit
BUILD=$(realpath "$1")
OUT=$(cd "$(dirname "$2")" && pwd)/$(basename "$2") || exit 2
cd "$BUILD" || exit 2
compile=$(ninja -t commands $NAME | grep -- "-c .*/$NAME.cpp" | tail -n 1)
link=$(ninja -t commands $NAME | tail -n 1)
if [[ -z $compile ]]; then
  echo "no Ninja target $NAME in $BUILD"
  exit 2
fi
# Without the outputs of the build: object, dependency file.
compile=$(sed "s#-MD -MT [^ ]* -MF [^ ]*##; s#-o [^ ]*$NAME.cpp.o##" <<< "$compile")

unused=$(eval "$compile -fsyntax-only -Wunused" 2>&1 | grep "\[-Wunused" | grep "$NAME/" | sort -u)
status=0
if [[ -n $unused ]]; then
  echo "FAIL  unused code"
  echo "$unused"
  status=1
else
  echo "PASS  no unused code"
fi

if eval "${compile/-DNDEBUG/} -O1 -UNDEBUG -o $OUT.o" > "$OUT.log" 2>&1 &&
   eval "$(sed "s#[^ ]*$NAME.cpp.o#$OUT.o#; s#-o [^ ]*/$NAME #-o $OUT #" <<< "$link")" >> "$OUT.log" 2>&1; then
  rm -f "$OUT.o"
  echo "PASS  $OUT"
else
  echo "FAIL  see $OUT.log"
  status=1
fi
exit $status
