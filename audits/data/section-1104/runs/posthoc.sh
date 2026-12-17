#!/bin/bash
# Audit 1104 POST HOC (exploratory, after the rules were evaluated): what stops L in run A.  2P1/2, F = 0, U0 1e-5, TEND 100 000.
#   X1 start (2; 0.975): same L as the stall, no J history.  X2 start A, field memory GAM 1e-4 (early traces fade).  X3 start A, chi force off.  X4 start A, psi force on, W 2.
set -u; export LC_ALL=C; D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1104; export B=$S/local1104 O=$D/out/post; mkdir -p $O
python3 -B $D/runs/jobs1104.py | grep '^A_F0 ' | sed 's/^A_F0 //; s/TEND=200000/TEND=100000/' > $S/a.txt; A=$(cat $S/a.txt); E=$(python3 -c 'print((1-(0.975/2)**2)**.5)')
{ echo "X1 $A N0=2.0 E0=$E"; echo "X2 $A GAM=1e-4"; echo "X3 $A KAPR=0"; echo "X4 $A W=2"; } | xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; n=$0; nice -n 5 env "$@" $B > $O/$n.txt 2>$O/$n.err && echo "done $n $(date +%T)" || echo "FAIL $n"'
