#!/bin/bash
# Audit 1158: 8 runs (A/B x N/P x F0/F1) with ../../section-1107/local1107.cpp at W 0.5, DX 0.1, U0 1e-7 (A) and 1e-6 (B), to TEND 1e6.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1158; B=$S/local1107; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1107/local1107.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1158.py > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
