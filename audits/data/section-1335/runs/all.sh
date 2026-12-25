#!/bin/bash
# Audit 1335: 28 runs of local1325 (unchanged) with form-P settings, xargs -P 3, nice 5, ulimit -v 2500000; L95 first (longest).
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1335; B=$S/local1325b; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1335.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
