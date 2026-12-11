#!/bin/bash
# Audit 983: consistent copy -- angular phase (RADANG 1) + precession average for all states (RADSYM 2) -- 8 runs, program ../section-982/local982.cpp; seeds from runs981.tar.xz.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s983; B=$S/local982
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-982/local982.cpp || { echo BLAD kompilacja; exit 1; }
tar -xJf $D/../section-981/runs/runs981.tar.xz -C $S runs/A_S_F0.0 runs/A_S_F0.1 runs/A_S_F1.0 runs/A_S_F1.1 runs/A_S_pPs.0 runs/A_S_pPs.1 runs/A_S_oPs.0 runs/A_S_oPs.1 && cp $S/runs/A_S_* $O/ || { echo BLAD zarodki; exit 2; }
echo "build $(date +%T)"; export B O
python3 $D/runs/jobs983.py $O | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs: $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
echo "ALLDONE $(date +%T)"
