#!/bin/bash
# Audit 995: controls of the exact-Tulczyjew default in the conservative sum of p814 (new code): N_Z = 994 ZX (o-Ps, p-Ps, H F0, H F1),
# G_Z (EXACT_LEGACY) = 835 ZS, E_ZT (explicit 835 form) = 835 ZS, N_O = 836 OS; production sets 2 and 5Ps = 861 archive.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s995; D=$R/audits/data/section-995; O=$D/out/runs
rm -rf $S; mkdir -p $S $O
( cd $R && g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules audits/data/section-814/p814.cpp -o $S/p814 $(root-config --libs) ) || { echo "BLAD kompilacja"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/prod/ && ( cd $S/prod && make -j3 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD produkcja"; exit 1; }
echo "build $(date +%T)"; export S O
for t in "2 --mode statistical --phenomenon 2 --runs 16 --seed 466" "5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"; do set -- $t; tag=$1; shift
  mkdir -p $S/reg/$tag; ( ulimit -v 2500000; cd $S/reg/$tag; $S/prod/crem_interactions "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "prod $tag $(date +%T)"; done
B="MODE=est QSPIN=1 BUDGET=60 CREM_PAIR_TORQUE=200 CREM_PAIR_QM1S=1 CREM_DEBUG_BORN=1 CREM_EMISSION_LEDGER=1 CREM_PAIR_QM1S_TRACE=1e-12 BEXT=0.01 CREM_PAIR_TORQUE_ANYL=1 CREM_PAIR_TORQUE_APO=0.5 CREM_PAIR_TORQUE_PASS=1 CREM_SECULAR_NODES=1 NLEV=2 CREM_PAIR_TORQUE_APSE=1 CREM_MECHANICAL_STEPS_PER_ORBIT=2048"
PS="CREM_PAIR_TORQUE_PS=1 PAIR=electron,positron"; HY="PAIR=proton,electron"; C=CREM_PAIR_TORQUE_CONSERVATIVE=1
E=0.9551918755393795; FC=0.66666666666666663
{ X="$C"
    echo "N_Z_ops 5 $B $PS $X LFRAC=$E PHEN=2"
    echo "N_Z_pps 5 $B $PS $X LFRAC=$E PHEN=1"
    echo "N_Z_H0 5 $B $HY $X LFRAC=$E PHEN=1"
    echo "N_Z_H1 5 $B $HY $X LFRAC=$E PHEN=2"
  echo "G_Z 5 $B $HY $C CREM_THOMAS_TULCZYJEW_EXACT_LEGACY=1 LFRAC=$E PHEN=1"
  echo "E_ZT 5 $B $HY $C CREM_THOMAS_TULCZYJEW_INSTANT=1 CREM_THOMAS_TULCZYJEW_START=1 LFRAC=$E PHEN=1"
  echo "N_O 5 $B $PS LFRAC=$E PHEN=2"; } |
xargs -P 4 -L 1 bash -c 'ulimit -v 2500000; name=$0; seed=$1; shift
  env "$@" $S/p814 $seed >/dev/null 2>$O/$name.err && echo "done $name $(date +%T)" || echo "FAIL $name $(date +%T)"'
echo "ALLDONE $(date +%T)"
