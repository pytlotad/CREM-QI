#!/bin/bash
# Audit 888: drag law referenced to the n = 1 lock energy (E1L) with field debt repayment (GRET 3) -- R4, A4, A5, A0 x 4 channels
# -- 16 runs + 3 byte-control pairs (local888 with E1L, E2L, PSUM unset vs local887).
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8888-4cfd-898e-1a9b53a01ab2/scratchpad/s888; B=$S/local888
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local888.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local887 $D/../section-887/local887.cpp || { echo BLAD kompilacja 887; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  for P in local887 local888; do X=$S/$P; k=${P#local}
    env N0=2.02 E0=0 TEND=3000 $X > $O/C1_$k.txt
    env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 GRET=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 $X > $O/C2_$k.txt
    env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $X > $O/C3_$k.txt; done )
for k in 1 2 3; do cmp -s $O/C${k}_887.txt $O/C${k}_888.txt && echo "C$k IDENT" || echo "C$k ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs888.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
