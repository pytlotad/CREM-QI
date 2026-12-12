#!/bin/bash
# Audit 1018: run jobs from jobs1018.py (args passed through: none = stage G + K; "C kT GT" = stage C).  LC_ALL=C.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); B=/tmp/claude-1000/s/069245006898/scratchpad/s1018/lock744
mkdir -p $(dirname $B) $D/out/runs; g++ -O3 -march=native -std=c++17 -o $B $D/../section-744/lock744.cpp || exit 1
python3 $D/runs/jobs1018.py "$@" | xargs -P 4 -d '\n' -I{} bash -c '
  IFS="|" read -r N E A <<< "{}"; ulimit -v 2500000; s=$(date +%s)
  if env $E '"$B"' $A > '"$D"'/out/runs/$N.txt 2> '"$D"'/out/runs/$N.err; then echo "done $N $(( $(date +%s) - s ))"; else echo "FAIL $N"; fi'
echo "ALLDONE $(date +%H:%M:%S)"
