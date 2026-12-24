#!/bin/bash
# Audit 1308: old (221e5b82) and new (CREM_INFLIGHT_EVENT dynamics behind a switch) builds of crem_interactions; F: file control
# (phenomenon 5, 50 runs, seed 551, switches unset); N0 / S1 / S5 / S8: e+e- K_CM 0,5 eV (beams 0,25 eV, sigma 0), Rayleigh b
# sigma_b 300 pm, CREM_NO_FORCED_CAPTURE=1, CREM_CAPTURE_DUMP=1, 200 events, seed 1306 (the events of 1306/1307):
# N0 without the event switch, S1 with it at scale 1, S5 at CREM_INFLIGHT_SCALE=1e5, S8 at 1e8.  Sequential, ulimit 4 GB.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1308; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 221e5b82 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
A="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 300 --runs 200 --seed 1306"
B="CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1"
run N0 $B $S/new/crem_interactions $A
run S1 $B CREM_INFLIGHT_EVENT=1 $S/new/crem_interactions $A
run S5 $B CREM_INFLIGHT_EVENT=1 CREM_INFLIGHT_SCALE=1e5 $S/new/crem_interactions $A
run S8 $B CREM_INFLIGHT_EVENT=1 CREM_INFLIGHT_SCALE=1e8 $S/new/crem_interactions $A
mkdir -p $R/audits/data/section-1308/out/runs
for t in F_old F_new N0 S1 S5 S8; do mkdir -p $R/audits/data/section-1308/out/runs/$t; cp $S/reg/$t/rc.txt $R/audits/data/section-1308/out/runs/$t/; done
for t in N0 S1 S5 S8; do grep '^CAPDUMP' $S/reg/$t/out.txt > $R/audits/data/section-1308/out/runs/$t/capdump.txt; grep '^INFLIGHTEVENT1308' $S/reg/$t/err.txt > $R/audits/data/section-1308/out/runs/$t/events.txt; done
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
