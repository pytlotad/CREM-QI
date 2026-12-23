#!/bin/bash
# Audit 1275: basin of n = 1 from below (local878.cpp unchanged, as 880 / 1273) -- 4 long + 16 short + 4 control runs, xargs -P 2, nice 5.
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1275; B=$S/local878; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-878/local878.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1275.py | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs $(wc -l < $S/jobs.txt)"
xargs -P 2 -L 1 bash -c 'ulimit -v 2500000; name=$0; grep -q "^# END" $O/$name.txt 2>/dev/null && { echo "skip $name (END)"; exit 0; }; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
