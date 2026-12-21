#!/bin/bash
# Audit 1215: ANN 0 identity check (local1215 vs local1214, 3000 a.u.), then 4 Ps runs on the S orbit (2, 1/2) to 2e5, xargs -P 4.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1215; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1215 $D/local1215.cpp && g++ -O3 -march=native -std=c++17 -o $S/local1214 $D/../section-1214/local1214.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1215.py > $S/jobs.txt
Z=$(grep '^O_k2 ' $S/jobs.txt | sed 's/^[^ ]* //; s/ ANN=1 / ANN=0 /; s/TEND=200000$/TEND=3000/')
( ulimit -v 2500000; env $Z $S/local1214 > $S/id_a.txt; env $Z $S/local1215 > $S/id_b.txt ); cmp -s $S/id_a.txt $S/id_b.txt && echo "H1215i TAK (ANN 0 bajtowo = local1214)" || echo "H1215i NIE"
B=$S/local1215; export B O; xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
