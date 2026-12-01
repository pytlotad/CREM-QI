#!/bin/bash
# Audit 904: L2 quasi-3D (D3, SOF, TILT) -- program local904.cpp (local903 + D3 / SOF / TILT) -- 38 runs (P 12, Z 4, S 12, F 4, T 6), MODE 0.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s904; B=$S/local904
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local904.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 $D/runs/jobs904.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
