#!/bin/bash
# Audit 1345: 24 runs of local1325 (unchanged).  Stage A (12 dumps, N0 1.00, N = 5 / 10 / 20 passes), stage B (12 L runs with LOADF, longest first);
# xargs -P 3, nice 5, ulimit -v 2500000; CPU otherwise free.  Dumps in scratch s1345 (removed after the audit).
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1345; B=$S/local1325b; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1345.py A $S > $S/jobsA.txt; python3 -B $D/runs/jobs1345.py B $S > $S/jobsB.txt; echo "jobs A $(wc -l < $S/jobsA.txt) B $(wc -l < $S/jobsB.txt)"
run() { xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $1; }
run $S/jobsA.txt
for c in H_F0 H_F1 Ps_o Ps_p; do for n in 5 10 20; do [ -s $S/${c}_N$n.bin ] || { echo "BRAK zrzutu ${c}_N$n"; exit 2; }; done; done; echo "A done $(date +%T)"
run $S/jobsB.txt
echo "ALLDONE $(date +%T)"
