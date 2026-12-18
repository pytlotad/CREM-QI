#!/bin/bash
# Audit 1123: synthesis of Cap(W) for 1S, 2S, 2P1/2 with synth1123.py (= ../section-1122/synth1122.py, memory-bounded neighbour query; ulimit -v 2500000).
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")" && pwd); S=$D/synth1123.py
for st in "1S 1 0.5" "2S 2 0.5" "2P12 2 1"; do set -- $st
  echo "start $1 $(date +%T)"; N=$2 L=$3 bash -c "ulimit -v 2500000; exec nice -n 5 \"\$@\"" _ python3 -B $S 0.0625 0.125 0.25 0.5 1.0 > $D/out/synth_$1.txt || echo "FAIL $1"; done
echo "ALLDONE $(date +%T)"
