#!/bin/bash
# Audit 884: a_1 floor (F, L: RR=5 without drag) + field energy return (R1 GRET=1 to radiation, R2 GRET=2 to the particle; 882 law RR=4)
# -- 44 runs + 3 byte-control pairs (local884 GRET 0 vs local883).
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s884; B=$S/local884
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local884.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local883 $D/../section-883/local883.cpp || { echo BLAD kompilacja 883; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  for P in local883 local884; do X=$S/$P; [ $P = local884 ] && X=$B; k=${P#local}
    env N0=2.02 E0=0 TEND=3000 $X > $O/C1_$k.txt
    env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 $X > $O/C2_$k.txt
    env N0=2.02 E0=0 TEND=3000 W=2.0 DX=0.4 RR=5 GBAL=1 PFIX=5.68e-5 TDRAG=1000 $X > $O/C3_$k.txt; done )
for k in 1 2 3; do cmp -s $O/C${k}_883.txt $O/C${k}_884.txt && echo "C$k IDENT" || echo "C$k ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs884.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
