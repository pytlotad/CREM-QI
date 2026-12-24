#!/bin/bash
# Audit 1309: old (1fa36af9) and new (CREM_INFLIGHT_EVENT: annihilation also at the point-particle boundary) builds of
# crem_interactions.  F: file control (phenomenon 5, 50 runs, seed 551, switches unset).  B0 / B1 / B8: e+e- K_CM 0,5 eV, fixed
# b = 10 pm (CREM_FIXED_IMPACT_PM, sigma_b 100 pm for the geometry), 50 events, seed 1309: B0 without the event switch, B1 at scale 1,
# B8 at CREM_INFLIGHT_SCALE=1e8 with the 1306/1307 prints for the channel.  S5 / S8: the 1308 runs (Rayleigh sigma_b 300 pm,
# 200 events, seed 1306) at scale 1e5 / 1e8 on the new build.  Sequential, ulimit 4 GB.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1309; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 1fa36af9 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
B="CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1"
P="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 50 --seed 1309"
run B0 $B CREM_FIXED_IMPACT_PM=10 $S/new/crem_interactions $P
run B1 $B CREM_FIXED_IMPACT_PM=10 CREM_INFLIGHT_EVENT=1 $S/new/crem_interactions $P
run B8 $B CREM_FIXED_IMPACT_PM=10 CREM_INFLIGHT_EVENT=1 CREM_INFLIGHT_SCALE=1e8 CREM_INFLIGHT_ANNIHILATION=1 CREM_INFLIGHT_BORN=1 $S/new/crem_interactions $P
A="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 300 --runs 200 --seed 1306"
run S5 $B CREM_INFLIGHT_EVENT=1 CREM_INFLIGHT_SCALE=1e5 $S/new/crem_interactions $A
run S8 $B CREM_INFLIGHT_EVENT=1 CREM_INFLIGHT_SCALE=1e8 $S/new/crem_interactions $A
O=$R/audits/data/section-1309/out/runs
for t in F_old F_new B0 B1 B8 S5 S8; do mkdir -p $O/$t; cp $S/reg/$t/rc.txt $O/$t/; done
for t in B0 B1 B8 S5 S8; do grep '^CAPDUMP' $S/reg/$t/out.txt > $O/$t/capdump.txt; grep '^INFLIGHTEVENT1308' $S/reg/$t/err.txt > $O/$t/events.txt; done
grep '^INFLIGHT130[67]' $S/reg/B8/err.txt > $O/B8/inflight.txt
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
