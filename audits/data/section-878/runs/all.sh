#!/bin/bash
# Audit 878: own field frequency (energy bins) -- equivalence pairs E and scripted jumps B, Z; 34 runs + byte controls.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s878; B=$S/local878
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local878.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local877 $D/../section-877/local877.cpp || { echo BLAD kompilacja 877; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  env N0=1.02 E0=0 TEND=3000 $S/local877 > $O/C1_877.txt; env N0=1.02 E0=0 TEND=3000 $B > $O/C1_878.txt
  env N0=1.02 E0=0.95 TEND=3000 $S/local877 > $O/C2_877.txt; env N0=1.02 E0=0.95 TEND=3000 $B > $O/C2_878.txt )
for k in 1 2; do cmp -s $O/C${k}_877.txt $O/C${k}_878.txt && echo "C$k IDENT" || echo "C$k ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs878.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
