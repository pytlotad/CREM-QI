#!/bin/bash
# Audit 1230: 2 Ps runs (C 274) on the 1S Langer orbit, local1215 unchanged (section-1215), xargs -P 2.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1230; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1215 $D/../section-1215/local1215.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1230.py > $S/jobs.txt
B=$S/local1215; export B O; xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
