#!/bin/bash
# Audit 883: drag power from the field ring beat (RR=5, a_n from angular harmonics) + 882 law at low f (S) -- 17 runs + 3 byte-control pairs (local883 vs local882).
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s883; B=$S/local883
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local883.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local882 $D/../section-882/local882.cpp || { echo BLAD kompilacja 882; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  env N0=2.02 E0=0 TEND=3000 $S/local882 > $O/C1_882.txt; env N0=2.02 E0=0 TEND=3000 $B > $O/C1_883.txt
  env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 $S/local882 > $O/C2_882.txt; env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 $B > $O/C2_883.txt
  env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $S/local882 > $O/C3_882.txt; env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $B > $O/C3_883.txt )
for k in 1 2 3; do cmp -s $O/C${k}_882.txt $O/C${k}_883.txt && echo "C$k IDENT" || echo "C$k ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs883.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
