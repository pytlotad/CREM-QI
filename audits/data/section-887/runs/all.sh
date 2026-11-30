#!/bin/bash
# Audit 887: field debt repayment -- signed return 2 Gamma E_f to radiation (GRET 3, EDEB 0 / 1e-5 / 1e-4 / 1e-3) or to the particle (GRET 4, EDEB 1e-3)
# -- 20 runs + 3 byte-control pairs (local887 vs local886 at GRET 0 / 1, EDEB 0); reference B = archive 884 R1 f 3000 / 6000.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s887; B=$S/local887
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local887.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local886 $D/../section-886/local886.cpp || { echo BLAD kompilacja 886; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  for P in local886 local887; do X=$S/$P; k=${P#local}
    env N0=2.02 E0=0 TEND=3000 $X > $O/C1_$k.txt
    env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 GRET=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 $X > $O/C2_$k.txt
    env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $X > $O/C3_$k.txt; done )
for k in 1 2 3; do cmp -s $O/C${k}_886.txt $O/C${k}_887.txt && echo "C$k IDENT" || echo "C$k ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs887.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
