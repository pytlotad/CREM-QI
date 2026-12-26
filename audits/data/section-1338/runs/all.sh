#!/bin/bash
# Audit 1338: K1 (1 short run vs 1335 archive) + 4 hydrogen capture runs, local1325 unchanged.  xargs -P 3, CPU otherwise free.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1338; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1325 $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
{ python3 -B $D/runs/jobs1338.py B; python3 -B $D/runs/jobs1338.py K; } > $S/jobs.txt
echo "jobs $(wc -l < $S/jobs.txt)"; export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $S/local1325 > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
