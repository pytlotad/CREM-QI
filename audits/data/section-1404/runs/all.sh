#!/bin/bash
# Audit 1404: K1 (local1404 with LLACC unset = local1325 bytewise, 2 short runs), then 8 runs (1S R lines, 2P A lines; SRET 0 SAVG 0 GBAL 1 LLACC 1), xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1404; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1404 $D/local1404.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1325 $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
python3 -B $D/../section-1325/runs/jobs1325.py B X > $S/k1jobs.txt
for c in R_H_F0 R_Ps_o; do l=$(grep "^$c " $S/k1jobs.txt | cut -d' ' -f2- | sed 's/TEND=300000/TEND=1000/')
  ( ulimit -v 2500000; env $l $S/local1325 > $S/k1_old_$c.txt; env $l $S/local1404 > $S/k1_new_$c.txt )
  cmp -s $S/k1_old_$c.txt $S/k1_new_$c.txt && echo "K1 $c identyczne" || echo "K1 $c ROZNE"; done | tee $D/out/k1.txt
python3 -B $D/runs/jobs1404.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
export S O
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $S/local1404 > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
