#!/bin/bash
# Audit 1446: build local1419, local1159, local1215 (unchanged) to scratch s1446; K1 (24 short runs), then 12 RR 2 runs, xargs -P 3.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1446; O=$D/out/runs; mkdir -p $S $O $D/out/k1
for p in 1419 1159 1215; do g++ -O3 -march=native -std=c++17 -o $S/local$p $D/../section-$p/local$p.cpp || { echo BLAD kompilacja $p; exit 1; }; done
echo "build $(date +%T)"
python3 -B $D/runs/jobs1446.py K > $S/jobsK.txt; python3 -B $D/runs/jobs1446.py P > $S/jobsP.txt; echo "jobs $(wc -l < $S/jobsK.txt) $(wc -l < $S/jobsP.txt)"
export S O D
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; bin=$1; shift; nice -n 5 env "$@" $S/$bin > $D/out/k1/$name.txt 2>&1 && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobsK.txt
echo "K1 $(date +%T)"
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; bin=$1; shift; nice -n 5 env "$@" $S/$bin > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobsP.txt
echo "ALLDONE $(date +%T)"
