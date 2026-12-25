#!/bin/bash
# Audit 1312: which part of the retarded spin sector breaks the pair energy in close e+e- passes (1310/1311).  Old (9afb04d4) and
# new (CREM_SPIN_PART_OFF probe) builds.  F: file control (phenomenon 5, 50 runs, seed 551).  Arms at b = 30 / 60 pm, e+e- K_CM
# 0,5 eV, sigma_b 100 pm, CREM_NO_FORCED_CAPTURE=1, CREM_CAPTURE_DUMP=1, 20 events, seed 1310 (= 1310 T3 / 1311 A0): A0 baseline,
# OMq / OqM / OMM / OT one part removed, OALL all four removed.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1312; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 9afb04d4 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
B="CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1"
P="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1310"
for b in 30 60; do
  run A0_b$b $B CREM_FIXED_IMPACT_PM=$b $S/new/crem_interactions $P
  for part in Mq qM MM T; do run O${part}_b$b $B CREM_FIXED_IMPACT_PM=$b CREM_SPIN_PART_OFF=$part $S/new/crem_interactions $P; done
  run OALL_b$b $B CREM_FIXED_IMPACT_PM=$b CREM_SPIN_PART_OFF=Mq,qM,MM,T $S/new/crem_interactions $P
done
O=$R/audits/data/section-1312/out/runs
for d in $S/reg/*; do t=$(basename $d); mkdir -p $O/$t; cp $d/rc.txt $O/$t/; grep '^CAPDUMP' $d/out.txt > $O/$t/capdump.txt; done
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
