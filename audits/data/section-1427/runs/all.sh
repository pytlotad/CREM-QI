#!/bin/bash
# Audit 1427: build local1427 and local1426 to scratch s1427; 74 jobs (52 survey TEND 1, 16 byte, 6 rejections), xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1427; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1427 $D/local1427.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1426 $D/../section-1426/local1426.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
python3 -B $D/runs/jobs1427.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; bin=$1; shift; nice -n 5 env "$@" $S/$bin > $O/$name.txt 2>$O/$name.err; echo "rc $name $?"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
