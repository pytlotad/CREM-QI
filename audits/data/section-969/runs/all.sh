#!/bin/bash
# Audit 969: seed orientation / size -- 5 runs, program local969.cpp; 1s dumps extracted from ../section-968/runs/runs968.tar.xz.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s969; B=$S/local969
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local969.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
tar -C $D/out -xJf $D/../section-968/runs/runs968.tar.xz --wildcards '*.rad'; ls $O/*.rad
python3 $D/runs/jobs969.py $O | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
