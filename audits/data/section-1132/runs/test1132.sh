#!/bin/bash
# Audit 1132 rule r: local1132 without CHISP = local1107 byte for byte (job L2PM_F0 without CHISP, TEND 2000).
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1132t; mkdir -p $S
g++ -O3 -march=native -std=c++17 -o $S/a $D/../section-1107/local1107.cpp && g++ -O3 -march=native -std=c++17 -o $S/b $D/local1132.cpp || { echo BLAD; exit 1; }
j=$(python3 -B $D/runs/jobs1132.py | grep '^L2PM_F0 ' | cut -d' ' -f2- | sed 's/ CHISP=0//; s/$/ TEND=2000/')
(ulimit -v 2500000; env $j $S/a > $S/a.txt; env $j $S/b > $S/b.txt); cmp $S/a.txt $S/b.txt && echo "IDENTYCZNE $(wc -l < $S/a.txt) linii" || echo ROZNE
