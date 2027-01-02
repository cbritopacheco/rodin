#!/bin/bash
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
#
# Finds the CUDA kernels that a program launches and does not register. nvcc and the
# host compiler can disagree on a constant expression; the program then builds without
# a warning and stops at the first launch of the kernel with
# cudaErrorInvalidResourceHandle. No GPU is needed.
#
# The names of a kernel in the host and in the device can differ, as in an anonymous
# namespace, so the check is on the function that registers them.
#
# Usage: dev/check_device_kernels.sh <object or executable>...
set -u
work=$(mktemp -d) || exit 2
trap 'rm -rf "$work"' EXIT
status=0
for file in "$@"; do
  # Address, section, size and name of each function.
  objdump -t "$file" | awk '$3 == "F" { print $1, $4, $5, $NF }' > "$work/functions"
  # The launchers are local functions of the host.
  awk '$4 ~ /^_ZN6Kokkos4ImplL[0-9]*cuda_parallel_launch/ { print $1, $4 }' \
    "$work/functions" | sort > "$work/launched"
  # Addresses that the registering functions take. A relocation of an object is four
  # bytes before its target; an executable has the target in a comment, or in the
  # instruction if it is not position independent.
  grep -E '__nv_cudaEntityRegisterCallback|__sti____cudaRegisterAll' "$work/functions" \
    | while read -r start section size _; do
        objdump -dr --no-show-raw-insn -j "$section" --start-address="0x$start" \
          --stop-address=$((0x$start + 0x$size)) "$file"
      done \
    | sed -nE 's/.*R_X86_64_PC32\s+\.text([+-]0x[0-9a-f]+).*/4 \1/p; s/.*# ([0-9a-f]+) <.*/0 0x\1/p; s/.*mov +\$(0x[0-9a-f]{6,}),.*/0 \1/p' \
    | while read -r shift address; do
        printf '%016x\n' $((address + shift))
      done | sort -u > "$work/registered"
  join -v 1 "$work/launched" "$work/registered" > "$work/missing"
  missing=$(wc -l < "$work/missing")
  echo "$file: $(wc -l < "$work/launched") kernels, $missing that the program does not register"
  [ -s "$work/launched" ] || { echo "  no kernel found: is it a CUDA program with symbols?"; status=1; }
  if [ "$missing" -gt 0 ]; then
    cut -d' ' -f2 "$work/missing" | c++filt | cut -c1-300 | head -5 | sed 's/^/  /'
    status=1
  fi
done
exit $status
