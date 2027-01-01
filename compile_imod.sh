#!/bin/bash
# Build the iMOD libraries and tools (imode, imc, imove, imodview).
#
# Thin wrapper around the CMake build (CMakeLists.txt), target imod_all.
#
# Usage: ./compile_imod.sh [gcc|intel] [extra cmake configure args...]
#   gcc      GCC toolchain; binaries/libraries carry the _gcc suffix
#   intel    Intel oneAPI icpx + MKL (requires icpx in PATH)
#   none     every configuration whose toolchain is available (gcc, plus
#            intel when icpx is found)
# Extra arguments are forwarded to the `cmake` configure step, e.g.
#   ./compile_imod.sh gcc -DCMAKE_PREFIX_PATH=/path/to/deps/prefix
#
# Build trees: build-gcc / build-intel next to this script (out-of-source).
# Executables are written to bin/, static libraries to <build dir>/lib.
set -e
ROOT="$(cd "$(dirname "$0")" && pwd)"
FLAV="${1:-all}"
case "$FLAV" in
  gcc|intel) shift ;;
  all|-*)    ;;                      # no flavor given (or args only)
  *)         echo "Usage: $0 [gcc|intel] [cmake args...]"; exit 2 ;;
esac
for a in "$@"; do
  case $a in -*) ;; *) echo "Usage: $0 [gcc|intel] [cmake args...]"; exit 2 ;; esac
done
case "$FLAV" in
  gcc)   FLAVORS="gcc" ;;
  intel) FLAVORS="intel" ;;
  *)     FLAVORS="gcc"; command -v icpx >/dev/null 2>&1 && FLAVORS="gcc intel" ;;
esac
case "$FLAV" in
  all|-*)
    if [ "$FLAVORS" = "gcc" ]; then
      echo "NOTE: icpx not found, skipping the intel configuration."
    fi ;;
esac

for F in $FLAVORS; do
  case $F in
    gcc)   OPTS=();                BUILD="$ROOT/build-gcc" ;;
    intel) OPTS=(-DIMOD_INTEL=ON); BUILD="$ROOT/build-intel" ;;
  esac
  echo "COMPILING & LINKING ALL iMOD TOOLS with CMake (flavor: $F)"
  cmake -S "$ROOT" -B "$BUILD" ${OPTS[@]+"${OPTS[@]}"} "$@"
  cmake --build "$BUILD" --target imod_all -j"$(nproc)"
done
echo "iMOD built. Binaries in $ROOT/bin, libraries in <build dir>/lib."
