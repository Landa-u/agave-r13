#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
rm -rf build-batch
mkdir build-batch
cd build-batch
qmake ../agave_batch.pro
make -j"${JOBS:-1}"
echo "Batch executable: $(pwd)/agave_batch"
