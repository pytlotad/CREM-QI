#!/bin/bash
# Audit 1355: 4 runs of local1325 (unchanged), muonium S (SPHI 1) / C (SPHI 0), F = 0 / F = 1.  Waits until the 1352 runs have finished
# (ALLDONE in ../section-1352/out/runs1352.log), so that the CPU is free; then xargs -P 3, nice 5, ulimit -v 2500000.
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1355; B=$S/local1325b; O=$D/out/runs; mkdir -p $S $O
until grep -q ALLDONE $D/../section-1352/out/runs1352.log; do sleep 60; done; echo "1352 wolne $(date +%T)"
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1355.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
