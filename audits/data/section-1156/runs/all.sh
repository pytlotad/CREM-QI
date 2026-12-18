#!/bin/bash
# Audit 1156: blind L7 at W = a0/(2 mu); phase 1: 4 x 1s (dumps), phase 2: 4 x 2p (SELFP 1).  Program ../section-1153/local1153.cpp.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1156r; B=$S/local1153
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1153/local1153.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
for ph in 1 2; do
  python3 -B $D/runs/jobs1156.py $ph $O | sed 's/[[:space:]]*$//' > $S/jobs$ph.txt; echo "phase $ph jobs: $(wc -l < $S/jobs$ph.txt) $(date +%T)"
  nice -n 5 xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs$ph.txt
done
echo "ALLDONE $(date +%T)"
