#!/bin/bash
# Audit 1396: 5 sequential runs of p1396 (nice 19); waits until audit 1395 runs <= 2 processes (limit -P 3).
set -u; export LC_ALL=C; ulimit -v 2500000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1396; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/p1396b $D/p1396.cpp || { echo BLAD kompilacja; exit 1; }
while [ "$(pgrep -c -x local1395b)" -ge 3 ]; do sleep 60; done
echo "start $(date +%T)"
run(){ name=$1; shift; nice -n 19 env T1=300000 TEND=660000 "$@" $S/p1396b > $O/$name.txt && echo "done $name $(date +%T)"; }
run B0 FX=0 TH=90; run P1 FX=1e-6 TH=90; run P2 FX=2e-6 TH=90; run P4 FX=4e-6 TH=90; run Z2 FX=2e-6 TH=0
echo "ALLDONE $(date +%T)"
