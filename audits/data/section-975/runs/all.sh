#!/bin/bash
# Audit 975: corrected copy write phase (RADW 1), |d12| over seed dumps -- 9 runs in two phases, program local975.cpp.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s975; B=$S/local975
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local975.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
for ph in 1 2; do
  python3 $D/runs/jobs975.py $ph $O | sed 's/[[:space:]]*$//' > $S/jobs$ph.txt; echo "jobs faza $ph: $(wc -l < $S/jobs$ph.txt)"; cat $S/jobs$ph.txt
  xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs$ph.txt
done
echo "ALLDONE $(date +%T)"
