#!/bin/bash
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
#
# Finds the CUDA kernels that a program launches and that its device code does
# not contain. nvcc and the host compiler can disagree on a constant expression;
# the program then builds without a warning and stops at the first launch of the
# kernel with cudaErrorInvalidResourceHandle. No GPU is needed.
#
# Usage: dev/check_device_kernels.sh <object or executable>...
set -u
command -v cuobjdump > /dev/null || { echo "cuobjdump is not in PATH" >&2; exit 2; }
work=$(mktemp -d) || exit 2
trap 'rm -rf "$work"' EXIT
status=0
for file in "$@"; do
  cuobjdump -elf "$file" 2> /dev/null | grep -oE '\.text\._Z[A-Za-z0-9_$]*cuda_parallel_launch[A-Za-z0-9_$]*' \
    | sed 's/^\.text\.//' | sort -u > "$work/device"
  # The host symbols are local, with an L before the length of the name.
  nm "$file" | awk '{ print $NF }' | grep '^_ZN6Kokkos4ImplL[0-9]*cuda_parallel_launch' \
    | sed -E 's/ImplL([0-9])/Impl\1/' | sort -u > "$work/host"
  comm -23 "$work/host" "$work/device" > "$work/missing"
  missing=$(wc -l < "$work/missing")
  echo "$file: $(wc -l < "$work/host") kernels, $missing without device code"
  [ -s "$work/host" ] || { echo "  no kernel found: is it a CUDA program with symbols?"; status=1; }
  if [ "$missing" -gt 0 ]; then
    c++filt < "$work/missing" | cut -c1-300 | head -5 | sed 's/^/  /'
    status=1
  fi
done
exit $status
