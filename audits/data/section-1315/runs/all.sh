#!/bin/bash
# Audit 1315: work ledger of the INSTANTANEOUS force set along close e+e- passes (print only, CREM_WORK_LEDGER_INSTANT, with the
# 1311 probe CREM_INTERACTION_CONSERVATIVE=1).  Old (2ec1b382) and new builds.  F: file control (phenomenon 5, 50 runs, seed 551).
# e+e- K_CM 0,5 eV, b = 30 / 60 pm, sigma_b 100 pm, CREM_NO_FORCED_CAPTURE=1, CREM_CAPTURE_DUMP=1, 20 events, seed 1310:
# I = instantaneous set with ledger (= 1311 AC + ledger), IR = same with --radiation-reaction disabled.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1315; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 2ec1b382 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
B="CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1 CREM_INTERACTION_CONSERVATIVE=1 CREM_WORK_LEDGER_INSTANT=1"
P="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1310"
for b in 30 60; do
  run I_b$b $B CREM_FIXED_IMPACT_PM=$b $S/new/crem_interactions $P
  run IR_b$b $B CREM_FIXED_IMPACT_PM=$b $S/new/crem_interactions $P --radiation-reaction disabled
done
O=$R/audits/data/section-1315/out/runs
for d in $S/reg/*; do t=$(basename $d); mkdir -p $O/$t; cp $d/rc.txt $O/$t/; grep '^CAPDUMP' $d/out.txt > $O/$t/capdump.txt; grep '^WORKISUM1315' $d/err.txt > $O/$t/worksum.txt; done
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
