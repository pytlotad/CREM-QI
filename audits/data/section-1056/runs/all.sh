#!/bin/bash
# Audit 1056: n = 3 locks on the total phase, C 137, 4 channels, from above and below (local878.cpp unchanged) -- 8 runs + 1 control.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1056; B=$S/local878
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-878/local878.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 $D/runs/jobs1056.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
cmp $O/C_O_P2_pPs.txt <(tar -xJOf $D/../section-880/runs/runs880.tar.xz runs/O_P2_pPs.txt) && echo "C IDENT" || echo "C ROZNE"
echo "ALLDONE $(date +%T)"
