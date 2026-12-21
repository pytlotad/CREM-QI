#!/bin/bash
# Audit 1207: two spinless Ps runs (KAPPA k4, k8) on the (1, 1/2) orbit to 2e5, local1159 unchanged, xargs -P 2.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1207; B=$S/local1159; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1207.py > $S/jobs.txt
export B O; xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
