#!/bin/bash
# Audit 1159: build parent and new programs, run the short WAUTO tests (runs/tests1159.py).
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1159; mkdir -p $S; export S
for p in ../section-1107/local1107 ../section-1153/local1153 local1159 local1159L; do g++ -O3 -march=native -std=c++17 -o $S/$(basename $p) $D/$p.cpp || { echo BLAD $p; exit 1; }; done
echo "build $(date +%T)"; ulimit -v 2500000; nice -n 5 python3 -B $D/runs/tests1159.py; echo "ALLDONE $(date +%T)"
