#!/bin/bash
# Audit 996: exact Tulczyjew hidden momentum in mode O (OX = default O + CREM_RETARDED_SPIN_EXACT=1) x {o-Ps, p-Ps, H F0, H F1} at u5e;
# control K_O (default O o-Ps u5e = 836 OS).
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s996; D=$R/audits/data/section-996; O=$D/out/runs
rm -rf $S; mkdir -p $S $O/K $O/OX
( cd $R && g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules audits/data/section-814/p814.cpp -o $S/p814 $(root-config --libs) ) || { echo "BLAD kompilacja"; exit 1; }
echo "build $(date +%T)"; export S O
B="MODE=est QSPIN=1 BUDGET=60 CREM_PAIR_TORQUE=200 CREM_PAIR_QM1S=1 CREM_DEBUG_BORN=1 CREM_EMISSION_LEDGER=1 CREM_PAIR_QM1S_TRACE=1e-12 BEXT=0.01 CREM_PAIR_TORQUE_ANYL=1 CREM_PAIR_TORQUE_APO=0.5 CREM_PAIR_TORQUE_PASS=1 CREM_SECULAR_NODES=1 NLEV=2 CREM_PAIR_TORQUE_APSE=1 CREM_MECHANICAL_STEPS_PER_ORBIT=2048"
PS="CREM_PAIR_TORQUE_PS=1 PAIR=electron,positron"; HY="PAIR=proton,electron"; X=CREM_RETARDED_SPIN_EXACT=1
E=0.9551918755393795
{ echo "K/K_O 5 $B $PS LFRAC=$E PHEN=2"
  echo "OX/D_F1_ops_u5e_s2048 5 $B $PS $X LFRAC=$E PHEN=2"
  echo "OX/D_F0_pps_u5e_s2048 5 $B $PS $X LFRAC=$E PHEN=1"
  echo "OX/D_F0_H_u5e_s2048 5 $B $HY $X LFRAC=$E PHEN=1"
  echo "OX/D_F1_H_u5e_s2048 5 $B $HY $X LFRAC=$E PHEN=2"; } |
xargs -P 5 -L 1 bash -c 'ulimit -v 2500000; name=$0; seed=$1; shift
  env "$@" $S/p814 $seed >/dev/null 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"'
echo "ALLDONE $(date +%T)"
