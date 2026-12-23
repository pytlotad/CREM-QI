#!/bin/bash
# Audit 1267: 6 Ps runs on the (2, 3/2) orbit at C = 274 (2 spinless references with local1159, 4 spin runs with local1214), xargs -P 2.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1267; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1214 $D/../section-1214/local1214.cpp && g++ -O3 -march=native -std=c++17 -o $S/local1159 $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1267.py > $S/jobs.txt
export S O; xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; prog=$0; name=$1; shift; nice -n 5 env "$@" $S/$prog > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
