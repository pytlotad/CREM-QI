#!/bin/bash
# Audit 1221: run all jobs (3 parallel, nice 5).  LC_ALL=C.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); B=/tmp/claude-1000/s/069245006898/scratchpad/s1221/lock1221
O=${OUTD:-out/runs}; mkdir -p $(dirname $B) $D/$O; g++ -O3 -march=native -std=c++17 -o $B $D/lock1221.cpp || exit 1
python3 -B $D/runs/jobs1221.py | xargs -P 3 -d '\n' -I{} bash -c '
  IFS="|" read -r N E A <<< "{}"; ulimit -v 2500000; s=$(date +%s)
  if env $E nice -n 5 '"$B"' $A > '"$D"'/'"$O"'/$N.txt 2> '"$D"'/'"$O"'/$N.err; then echo "done $N $(( $(date +%s) - s ))"; else echo "FAIL $N"; fi'
echo "ALLDONE $(date +%H:%M:%S)"
