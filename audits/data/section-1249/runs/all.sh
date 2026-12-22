#!/bin/bash
# Audit 1249: 1 spinless Ps run (B1_k4 + RCAN 1, C 137), local1249 (section-1249).
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1249; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1249 $D/local1249.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1249.py > $S/jobs.txt
B=$S/local1249; export B O; xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
