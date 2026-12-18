#!/bin/bash
# Audit 1112: 6 runs with ../local1112.cpp.   OUTD, TE: dry runs (TEND of N and K; P gets one fifth)
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1112; B=$S/local1112; O=${OUTD:-$D/out/runs}; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/local1112.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1112.py | awk -v te="${TE:-}" '{ if (te != "") $0 = $0 " TEND=" ($1 ~ /^P/ ? te / 5 : te); print }' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
