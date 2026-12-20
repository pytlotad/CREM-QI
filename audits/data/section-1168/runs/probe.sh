#!/bin/bash
# Audit 1168 stage A: start probes to t 15000; args: "NAME [N0]" ...  outputs out/probes/<NAME>_<tag>.txt, tag = N0 digits or "nom".
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1168; B=$S/local1159; O=$D/out/probes; mkdir -p $S $O
[ -x $B ] || g++ -O3 -march=native -std=c++17 -o $B $D/../section-1159/local1159.cpp || { echo BLAD kompilacja; exit 1; }
: > $S/probes.txt; for a in "$@"; do set -- $a; t=${2:-nom}; python3 -B $D/runs/jobs1168.py $1 15000 ${2:-} | sed "s/^$1 /$1_${t//./} /" >> $S/probes.txt; done
export B O; xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/probes.txt
echo "ALLDONE $(date +%T)"
