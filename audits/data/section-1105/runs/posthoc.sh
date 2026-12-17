#!/bin/bash
# Audit 1105 POST HOC (after the rules): does the return of L at GAM 1e-4 survive other starts?  2P1/2, L 1, J 2.01, 2.03, 2.05, 1.95, F = 0 / 1, U0 1e-5, TEND 80 000.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1105; export B=$S/local1104 O=$D/out/post; mkdir -p $O
for J in 2.01 2.03 2.05 1.95; do E=$(python3 -c "print((1-(1/$J)**2)**.5)"); for c in F0 F1; do echo "P${J}_$c $(python3 -B $D/runs/jobs1105.py | sed -n "s/^G10_$c //p") N0=$J E0=$E TEND=80000"; done; done |
xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; n=$0; nice -n 5 env "$@" $B > $O/$n.txt 2>$O/$n.err && echo "done $n $(date +%T)" || echo "FAIL $n"'
