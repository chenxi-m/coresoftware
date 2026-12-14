#!/bin/bash
set -eo pipefail
dir=${1:?fresh absolute calibration output directory}
mkdir -p "$dir"
test ! -e "$dir/generate" && test ! -e "$dir/tpc_heed_v1.bin" || exit 1
src=$(cd "$(dirname "$0")" && pwd)
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 >/dev/null
set -u
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -Wall -Wextra -I"$OFFLINE_MAIN/include" -I"$OFFLINE_MAIN/include/Garfield" "$src/generate.cc" \
  -L"$OFFLINE_MAIN/lib64" -lGarfield -lGarfieldRandom $(root-config --cflags --libs) -o "$dir/generate"
nice -n 12 "$dir/generate" "$dir" > "$dir/generate.log" 2>&1
python3 -B "$src/manifest.py" "$dir"
