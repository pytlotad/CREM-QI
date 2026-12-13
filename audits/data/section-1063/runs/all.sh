#!/bin/bash
# Audit 1063: 888 A4 x 4 with the drag switched off at DOFF 90000, TEND 150000 (local1063) + byte control C2 (no DOFF) vs local1061.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1063; B=$S/local1063
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local1063.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1061 $D/../section-1061/local1061.cpp || { echo BLAD kompilacja 1061; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  for P in local1061 local1063; do env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 GRET=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 DUDT=1 $S/$P > $O/C2_${P#local}.txt; done )
cmp -s $O/C2_1061.txt $O/C2_1063.txt && echo "C2 IDENT" || echo "C2 ROZNE"
echo "control $(date +%T)"
python3 $D/runs/jobs1063.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
