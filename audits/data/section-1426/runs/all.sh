#!/bin/bash
# Audit 1426: build local1426, local1424 (section-1424) and local1325 (section-1325) to scratch s1426; 18 runs (2 long 2P + 16 short), xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1426; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1426 $D/local1426.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1424 $D/../section-1424/local1424.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1325c $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
python3 -B $D/runs/jobs1426.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; bin=$1; shift; nice -n 5 env "$@" $S/$bin > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
