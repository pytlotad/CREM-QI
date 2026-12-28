#!/bin/bash
# Audit 1398: 13 runs of p1398 (KS), -P 3, nice 5.
set -u; export LC_ALL=C; ulimit -v 2500000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1398; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $S/p1398b $D/p1398.cpp || { echo BLAD kompilacja; exit 1; }
echo "start $(date +%T)"
cat > $S/jobs1398.txt <<'J'
B0 L0=0.5 FX=0 TH=90 PH=0
X1 L0=0.5 FX=1e-4 TH=90 PH=0
X2 L0=0.5 FX=2e-4 TH=90 PH=0
X4 L0=0.5 FX=4e-4 TH=90 PH=0
Y1 L0=0.5 FX=1e-4 TH=90 PH=90
Y2 L0=0.5 FX=2e-4 TH=90 PH=90
Y4 L0=0.5 FX=4e-4 TH=90 PH=90
Z1 L0=0.5 FX=1e-4 TH=0 PH=0
Z2 L0=0.5 FX=2e-4 TH=0 PH=0
Z4 L0=0.5 FX=4e-4 TH=0 PH=0
CB0 L0=1 FX=0 TH=90 PH=0
CY2 L0=1 FX=2e-4 TH=90 PH=90
CZ2 L0=1 FX=2e-4 TH=0 PH=0
J
export S O
xargs -P 3 -L 1 bash -c 'n=$0; nice -n 5 timeout 1800 env T0=0 T1=100000 TEND=440000 "$@" $S/p1398b > $O/$n.txt 2> $O/$n.err && echo "done $n $(date +%T)" || echo "BLAD $n $(date +%T)"' < $S/jobs1398.txt
echo "ALLDONE $(date +%T)"
