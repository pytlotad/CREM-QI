#!/bin/bash
# Audit 1344: 11 runs of local1325 (unchanged).  Stage A (4 dumps, N0 1.00), stage B (L x 4 with LOADF, R_H x 2, K_Ps_o); xargs -P 3, nice 5,
# ulimit -v 2500000; CPU otherwise free.  Dumps in scratch s1344 (removed after the audit).
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1344; B=$S/local1325b; O=$D/out/runs; mkdir -p $S $O
g++ -O3 -march=native -std=c++17 -o $B $D/../section-1325/local1325.cpp || { echo BLAD kompilacja; exit 1; }
echo "build $(date +%T)"; export B O
python3 -B $D/runs/jobs1344.py A $S > $S/jobsA.txt; python3 -B $D/runs/jobs1344.py B $S > $S/jobsB.txt; echo "jobs A $(wc -l < $S/jobsA.txt) B $(wc -l < $S/jobsB.txt)"
run() { xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; nice -n 5 env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $1; }
run $S/jobsA.txt; for c in H_F0 H_F1 Ps_o Ps_p; do [ -s $S/$c.bin ] || { echo "BRAK zrzutu $c"; exit 2; }; done; echo "A done $(date +%T)"
run $S/jobsB.txt
echo "ALLDONE $(date +%T)"
