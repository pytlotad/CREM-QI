#!/bin/bash
# Audit 1124 stage 1: synthesis on a finer W grid (../section-1123/synth1123.py, unchanged), then sel1124.py picks W* and U0.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")" && pwd); S=$D/../section-1123/synth1123.py
for st in "1S 1 0.5" "2S 2 0.5" "2P12 2 1"; do set -- $st
  echo "start $1 $(date +%T)"; N=$2 L=$3 bash -c "ulimit -v 2500000; exec nice -n 5 \"\$@\"" _ python3 -B $S 0.35 0.4 0.45 0.5 0.55 0.6 0.65 0.7 > $D/out/synth_$1.txt || echo "FAIL $1"; done
python3 -B $D/sel1124.py > $D/out/sel1124.txt; cat $D/out/sel1124.txt; echo "ALLDONE $(date +%T)"
