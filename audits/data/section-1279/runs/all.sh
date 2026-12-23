#!/bin/bash
# Audit 1279: L7 (local979) + classical zero-point noise -- 96 noise runs, 4 controls, 2 equivalence runs; programs local979 / local1279; seeds from runs978.tar.xz.
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1279; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/B979 $D/../section-979/local979.cpp || { echo BLAD kompilacja 979; exit 1; }
g++ -O3 -march=native -std=c++17 -o $S/B1279 $D/local1279.cpp || { echo BLAD kompilacja 1279; exit 1; }
tar -xJf $D/../section-978/runs/runs978.tar.xz -C $S runs/q100s2_S_F0.0 runs/q100s2_S_F0.1 runs/q100s2_S_F1.0 runs/q100s2_S_F1.1 runs/q100s2_S_pPs.0 runs/q100s2_S_pPs.1 runs/q100s2_S_oPs.0 runs/q100s2_S_oPs.1 && cp $S/runs/q100s2_S_* $O/ || { echo BLAD zarodki; exit 2; }
echo "build $(date +%T)"; export S O
python3 -B $D/runs/jobs1279.py $O | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; prog=$1; shift; if [ -f $O/$name.txt ] && grep -q "^# END" $O/$name.txt; then echo "skip $name"; exit 0; fi; nice -n 5 env "$@" $S/$prog > $O/$name.txt 2> $O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
