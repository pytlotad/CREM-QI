#!/bin/bash
# Audit 1214: SSD 0 identity check (local1214 vs local1159, 3000 a.u.), then 4 Ps runs with spin on the (2, 3/2) orbit to 2e5, xargs -P 4.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1214; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1214 $D/local1214.cpp && g++ -O3 -march=native -std=c++17 -o $S/local1159 $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1214.py > $S/jobs.txt
Z=$(python3 -B $D/../section-1205/runs/jobs1205.py | head -1 | sed 's/^[^ ]* //; s/TEND=200000$/TEND=3000/')
( ulimit -v 2500000; env $Z $S/local1159 > $S/id_a.txt; env $Z $S/local1214 > $S/id_b.txt ); cmp -s $S/id_a.txt $S/id_b.txt && echo "H1214i TAK (SSD 0 bajtowo = local1159)" || echo "H1214i NIE"
B=$S/local1214; export B O; xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
