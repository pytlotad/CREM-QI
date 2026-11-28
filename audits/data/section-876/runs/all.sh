#!/bin/bash
# Audit 876: field-density dipole (print only) in locked (L), unlocked (U) and field-free (K) runs at c 137; 20 runs + byte controls.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s876; B=$S/local876
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local876.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local875 $D/../section-875/local875.cpp || { echo BLAD kompilacja 875; exit 1; }
echo "build $(date +%T)"; export B O
CC="MODE=1 WDELAY=1 LL=1 C=10 N0=1.02 E0=0 TEND=3000"
( ulimit -v 2500000
  env $CC $S/local875 > $O/C1_875.txt; env $CC $B > $O/C1_876.txt; env $CC DIP=1 DIPT0=0 DIPP=1000 DIPW=8 $B > $O/C2_876dip.txt )
cmp -s $O/C1_875.txt $O/C1_876.txt && echo "C1 IDENT" || echo "C1 ROZNE"
grep -v '^# DIP' $O/C2_876dip.txt | grep -v '^# 876' | cmp -s - $O/C1_876.txt && echo "C2 IDENT" || echo "C2 ROZNE"
echo "control $(date +%T)"
python3 $D/runs/jobs876.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
