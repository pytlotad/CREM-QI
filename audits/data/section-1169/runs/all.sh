#!/bin/bash
# Audit 1169: three spinless circular-torus runs (ZH, ZX, ZP) to 1e6, local1159 WAUTO 1, xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1169; B=$S/local1159; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; : > $S/jobs.txt; for n in ZH ZX ZP; do python3 -B $D/runs/jobs1169.py $n 1000000 >> $S/jobs.txt; done
export B O; xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
