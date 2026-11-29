#!/bin/bash
# Audit 881: constant-power drag on the locked n = 2 state at wide field (local881 = local878 + RR=3) -- 29 runs + 2 byte-control pairs.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s881; B=$S/local881
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local881.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local878 $D/../section-878/local878.cpp || { echo BLAD kompilacja 878; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  env N0=2.02 E0=0 TEND=3000 $S/local878 > $O/C1_878.txt; env N0=2.02 E0=0 TEND=3000 $B > $O/C1_881.txt
  env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $S/local878 > $O/C2_878.txt; env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $B > $O/C2_881.txt )
for k in 1 2; do cmp -s $O/C${k}_878.txt $O/C${k}_881.txt && echo "C$k IDENT" || echo "C$k ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs881.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
