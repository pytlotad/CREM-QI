#!/bin/bash
# Audit 1328: steps per event pass in experiment 5 across beam energies (CREM_INTERACTION_STEP_BUDGET=1e12, wall fuse 120 s).
# K1: default D (no switch) vs 1327 K1.  K2: X with N 1600, no WALLCLOCK, vs 1327 S1.
# E_<K>: --interaction-energy-ev K --interaction-energy-sigma-ev 0, 20 events, seed 551, step budget 1e12, CREM_INTERACTION_WALLCLOCK_S=120.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1328; O=$R/audits/data/section-1328/out/runs
rm -rf $S; mkdir -p $S/new $S/reg $O
( cd $R && git archive HEAD -- . ":(exclude)audits" | tar -x -C $S/new ) && ( cd $S/new && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag $O/$tag; local t0=$(date +%s)
  ( cd $S/reg/$tag; nice -n 5 env CREM_CAPTURE_DUMP=1 "$@" > out.txt 2> err.txt; echo $? > rc.txt )
  cp $S/reg/$tag/rc.txt $O/$tag/; grep '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/capdump.txt; grep -v '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/summary.txt
  grep '^STEP1327' $S/reg/$tag/err.txt > $O/$tag/steps.txt; grep -v '^STEP1327' $S/reg/$tag/err.txt > $O/$tag/err.txt
  echo "run $tag rc $(cat $O/$tag/rc.txt) $(( $(date +%s) - t0 )) s $(date +%T)"; }
E=$S/new/crem_interactions
run K1 $E --mode statistical --phenomenon 5 --runs 50 --seed 551
run K2 CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_STEP_BUDGET=1600 $E --mode statistical --phenomenon 5 --runs 20 --seed 551
for K in 3 0.6 0.1 0.01 0.001 0.0001; do
  run E_$K CREM_INTERACTION_STEP_BUDGET=1000000000000 CREM_INTERACTION_WALLCLOCK_S=120 $E --mode statistical --phenomenon 5 --runs 20 --seed 551 \
      --interaction-energy-ev $K --interaction-energy-sigma-ev 0
done
echo "ALLDONE $(date +%T)"
