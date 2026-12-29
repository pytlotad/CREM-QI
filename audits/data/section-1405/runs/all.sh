#!/bin/bash
# Audit 1405: 6 runs of local1404 (unchanged), hydrogen 1S, KAPPA x5 / x20 with the field account, x20 control with the return; xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1405; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1404 $D/../section-1404/local1404.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
python3 -B $D/runs/jobs1405.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $S/local1404 > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
