#!/bin/bash
# Audit 1325: K1 (local1325 = local1215 bytewise without the new switches, 2 short runs), stage A (4 x 2P with DUMPF), stage B (8 x 1S: J with LOADF, R).
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1325; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/local1325 $D/local1325.cpp || { echo BLAD kompilacja; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/local1215 $D/../section-1215/local1215.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"
python3 -B $D/runs/jobs1325.py A $S > $S/jobsA.txt; python3 -B $D/runs/jobs1325.py B $S > $S/jobsB.txt
for c in A_H_F0 A_Ps_o; do l=$(grep "^$c " $S/jobsA.txt | cut -d' ' -f2- | sed -e 's/ DUMPF=[^ ]*//' -e 's/TEND=200000/TEND=1000/')
  ( ulimit -v 2500000; env $l $S/local1215 > $S/k1_old_$c.txt; env $l $S/local1325 > $S/k1_new_$c.txt )
  cmp -s $S/k1_old_$c.txt $S/k1_new_$c.txt && echo "K1 $c identyczne" || echo "K1 $c ROZNE"; done | tee $O/k1.txt
export S O
run() { xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $S/local1325 > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $1; }
run $S/jobsA.txt; echo "A done $(date +%T)"; run $S/jobsB.txt
echo "ALLDONE $(date +%T)"
