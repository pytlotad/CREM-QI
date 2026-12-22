#!/bin/bash
# Audit 1254: 2 runs of ../section-1159/local1159.cpp (unchanged), xargs -P 2, nice 5, ulimit 2.5 GB per process.  TE: override TEND (smoke).
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1254; B=$S/local1159; O=${OUTD:-$D/out/runs}; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; python3 -B $D/runs/jobs1254.py | awk -v te="${TE:-}" '{ if (te != "") $0 = $0 " TEND=" te; print }' > $S/jobs.txt
export B O; xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
