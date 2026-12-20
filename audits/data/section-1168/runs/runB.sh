#!/bin/bash
# Audit 1168 stage B: XP_F0, XP_F1 (nominal start) and XN_F0, XN_F1 (start N0* from stage A) to 1e6; usage: runB.sh N0*
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1168; B=$S/local1159; O=$D/out/runs; mkdir -p $S $O
[ -x $B ] || g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "start $(date +%T) N0* $1"; : > $S/jobs.txt
for F in F0 F1; do python3 -B $D/runs/jobs1168.py XP_$F 1000000 >> $S/jobs.txt; python3 -B $D/runs/jobs1168.py XN_$F 1000000 $1 >> $S/jobs.txt; done
export B O; xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
