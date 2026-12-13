#!/bin/bash
# Audit 1061: 888 A4 x 4 channels with DUDT 1 (print only) + byte controls C1-C3 (DUDT 0 and DUDT 1 without "#" lines vs local888).
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1061; B=$S/local1061
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local1061.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local888 $D/../section-888/local888.cpp || { echo BLAD kompilacja 888; exit 1; }
echo "build $(date +%T)"; export B O
( ulimit -v 2500000
  for P in local888 local1061 local1061d; do X=$S/${P%d}; k=${P#local}; ex=""; [ "$P" = local1061d ] && ex="DUDT=1"
    env N0=2.02 E0=0 TEND=3000 $ex $X > $O/C1_$k.txt
    env N0=2.02 E0=0 TEND=3000 RR=4 GBAL=1 GRET=1 PFIX=5.68e-5 TDRAG=1000 TJ=1000 NJ=1.865010 $ex $X > $O/C2_$k.txt
    env M1=1 G1=2.00231930436 N0=1.02 E0=0.85 TEND=3000 $ex $X > $O/C3_$k.txt; done )
for k in 1 2 3; do cmp -s $O/C${k}_888.txt $O/C${k}_1061.txt && echo "C$k DUDT0 IDENT" || echo "C$k DUDT0 ROZNE"
  cmp -s <(grep -v '^#' $O/C${k}_888.txt) <(grep -v '^#' $O/C${k}_1061d.txt) && echo "C$k DUDT1 dane IDENT" || echo "C$k DUDT1 dane ROZNE"; done
echo "control $(date +%T)"
python3 $D/runs/jobs1061.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
