#!/bin/bash
# Audit 1337: K1 (1 short run vs 1335 archive), A (2 runs local1215 to 2e5), B (4 capture runs local1325).  xargs -P 3, CPU otherwise free.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1337; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1215 $D/../section-1215/local1215.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1325 $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
{ python3 -B $D/runs/jobs1337.py A | sed 's|^|local1215 |'; python3 -B $D/runs/jobs1337.py K | sed 's|^|local1325 |'
  python3 -B $D/runs/jobs1337.py B | sed 's|^|local1325 |'; } > $S/jobs.txt
echo "jobs $(wc -l < $S/jobs.txt)"; export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; prog=$0; name=$1; shift; nice -n 5 env "$@" $S/$prog > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
