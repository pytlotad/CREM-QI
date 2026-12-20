#!/bin/bash
# Audit 1166: muonium 2P1/2 (N) F0, F1 to 1e6 from N0* = 2.0006227682 (1165), local1159 WAUTO 1; P runs reused from 1164.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1166; B=$S/local1159; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
: > $S/jobs.txt; for F in F0 F1; do python3 -B $D/../section-1165/runs/jobs1165.py MN_$F mu $F 2.0006227682 1000000 >> $S/jobs.txt; done; echo "jobs $(wc -l < $S/jobs.txt)"
tar -C $D/out -xJf $D/../section-1164/runs/runs1164.tar.xz runs/MP_F0.txt runs/MP_F1.txt && echo "P z 1164 rozpakowane"
xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
