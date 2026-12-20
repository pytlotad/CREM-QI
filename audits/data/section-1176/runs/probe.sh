#!/bin/bash
# Audit 1176 stage A: probes to t 15000 for XN_F0, XN_F1 with XRET 0; args: N0 values.  outputs out/probes/XN_F*_<N0 digits>.txt
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1176; B=$S/local1159; O=$D/out/probes; mkdir -p $S $O
[ -x $B ] || g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
: > $S/probes.txt; for n in "$@"; do for F in F0 F1; do python3 -B $D/runs/jobs1176.py XN_$F 15000 $n | sed "s/^XN_$F /XN_${F}_${n//./} /" >> $S/probes.txt; done; done
export B O; xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/probes.txt
echo "ALLDONE $(date +%T)"
