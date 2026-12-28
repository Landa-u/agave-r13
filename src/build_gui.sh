#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

command -v qmake >/dev/null 2>&1 || {
  echo "ERROR: qmake was not found. Install the Qt 5 development tools." >&2
  exit 1
}
command -v g++ >/dev/null 2>&1 || {
  echo "ERROR: g++ was not found." >&2
  exit 1
}

jobs="${JOBS:-1}"
case "$jobs" in
  ''|*[!0-9]*|0)
    echo "ERROR: JOBS must be a positive integer (recommended: JOBS=1)." >&2
    exit 1
    ;;
esac

rm -rf build-gui
mkdir build-gui
cd build-gui
qmake ../agave.pro
# Compile the formerly Qt-polluted symbolic core first.  This gives a short,
# reproducible failure if a GUI dependency is accidentally reintroduced into
# SSQ.h instead of burying it inside a parallel build.
make -j1 GM.o
make -j"$jobs"
echo "GUI executable: $(pwd)/agave"
