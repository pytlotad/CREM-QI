#!/bin/bash
# Audit 1421: build local1419 and local1325 (unchanged) to scratch s1421, 6 runs, xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1421; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1419 $D/../section-1419/local1419.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1325c $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
python3 -B $D/runs/jobs1421.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; bin=$1; shift; nice -n 5 env "$@" $S/$bin > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
