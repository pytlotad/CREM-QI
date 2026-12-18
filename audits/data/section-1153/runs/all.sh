#!/bin/bash
# Audit 1153: 4 SELFP runs + 2 control runs; program ../local1153.cpp (control also ../section-979/local979.cpp); seeds = 978 dumps from runs985.tar.xz.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1153r; B=$S/local1153; B9=$S/local979
mkdir -p $S; O=$D/out/runs; mkdir -p $O
g++ -O3 -march=native -std=c++17 -o $B $D/local1153.cpp && g++ -O3 -march=native -std=c++17 -o $B9 $D/../section-979/local979.cpp || { echo BLAD kompilacja; exit 1; }
tar -xJf $D/../section-985/runs/runs985.tar.xz -C $S runs/q100s2_S_F0.0 runs/q100s2_S_F0.1 runs/q100s2_S_F1.0 runs/q100s2_S_F1.1 runs/q100s2_S_pPs.0 runs/q100s2_S_pPs.1 runs/q100s2_S_oPs.0 runs/q100s2_S_oPs.1 && cp $S/runs/q100s2_S_* $O/ || { echo BLAD zarodki; exit 2; }
echo "build $(date +%T)"; export B B9 O
python3 -B $D/runs/jobs1153.py $O | sed 's/[[:space:]]*$//' > $S/jobs.txt; echo "jobs: $(wc -l < $S/jobs.txt)"; cat $S/jobs.txt
nice -n 5 xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; bin=$B; case $name in C9*) bin=$B9;; esac; env "$@" $bin > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs.txt
cmp $O/C0_P_F_H_F0_n2_L3_q10_k10.txt $O/C9_P_F_H_F0_n2_L3_q10_k10.txt && echo "CONTROL SAME" || echo "CONTROL DIFF"
echo "ALLDONE $(date +%T)"
