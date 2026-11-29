#!/bin/bash
# Audit 879 POST HOC (after the prereg results, outside the prereg set): longer runs for censored captures; C 137 spin-scale control.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s879; B=$S/local878
O=$D/out/runs_ph; mkdir -p $O; export B O
python3 $D/runs/jobs879.py | sed 's/[[:space:]]*$//' > $S/jobs_all.txt
{ for n in O_H1_F0 O_H1_F1 E_H1_F0 E_H1_F1; do grep "^$n " $S/jobs_all.txt | sed "s/^$n /XL_$n /; s/TEND=[0-9]*/TEND=120000/"; done
  grep "^R_P1_pPs " $S/jobs_all.txt | sed "s/^R_P1_pPs /XL_R_P1_pPs /; s/TEND=[0-9]*/TEND=200000/"
  for n in O_P1_oPs O_P1_pPs; do grep "^$n " $S/jobs_all.txt | sed "s/^$n /XC_$n /; s/\$/ C=137/"; done; } > $S/jobs_ph.txt
cat $S/jobs_ph.txt
xargs -P 3 -L 1 bash -c 'ulimit -v 2500000; name=$0; env "$@" $B > $O/$name.txt 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"' < $S/jobs_ph.txt
echo "ALLDONE $(date +%T)"
