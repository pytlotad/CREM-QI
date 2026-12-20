#!/bin/bash
# Audit 1165: start probes to t 15000 in parallel; args: "NAME PAIR F N0 [E0]" ...  outputs out/probes/NAME.txt
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1165; B=$S/local1159; O=$D/out/probes; mkdir -p $S $O
[ -x $B ] || g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
: > $S/probes.txt; for a in "$@"; do set -- $a; python3 -B $D/runs/jobs1165.py $1 $2 $3 $4 15000 ${5:-} >> $S/probes.txt; done
export B O; xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/probes.txt
