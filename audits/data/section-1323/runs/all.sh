#!/bin/bash
# Audit 1323: same-seed reproducibility of experiment 5.  Engine of HEAD (unchanged), scratch build, runs in scratch.
# X1..X4: CREM_FIXED_IMPACT_SIGMA=1, 20 events, seed 551 (as 1322 X); W1, W2: the same with CREM_INTERACTION_WALLCLOCK_S=200;
# D1, D2: default, 50 events, seed 551.  All with CREM_CAPTURE_DUMP=1.  Sequential.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1323; O=$R/audits/data/section-1323/out/runs
rm -rf $S; mkdir -p $S/new $S/reg $O
( cd $R && git archive HEAD -- . ":(exclude)audits" | tar -x -C $S/new ) && ( cd $S/new && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag $O/$tag; local t0=$(date +%s)
  ( cd $S/reg/$tag; nice -n 5 env CREM_CAPTURE_DUMP=1 "$@" > out.txt 2> err.txt; echo $? > rc.txt )
  cp $S/reg/$tag/rc.txt $O/$tag/; grep '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/capdump.txt; grep -v '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/summary.txt
  cp $S/reg/$tag/err.txt $O/$tag/err.txt
  echo "run $tag rc $(cat $O/$tag/rc.txt) $(( $(date +%s) - t0 )) s $(date +%T)"; }
X="--mode statistical --phenomenon 5 --runs 20 --seed 551"
for i in 1 2 3 4; do run X$i CREM_FIXED_IMPACT_SIGMA=1 $S/new/crem_interactions $X; done
for i in 1 2; do run W$i CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_WALLCLOCK_S=200 $S/new/crem_interactions $X; done
for i in 1 2; do run D$i $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551; done
echo "ALLDONE $(date +%T)"
