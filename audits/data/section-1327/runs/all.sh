#!/bin/bash
# Audit 1327: event budget in steps (CREM_INTERACTION_STEP_BUDGET) vs wall clock, experiment 5.  Engine of HEAD, scratch build, runs in scratch.
# K1: default (switch unset), D config (50 events, seed 551) -> compare with 1323 D1.
# C1: X config (CREM_FIXED_IMPACT_SIGMA=1, 20 events, seed 551) with budget 1e12 steps (no gate) -> calibration and compare with 1323 W1.
# N* = 2 significant digits of (sum steps / sum wall over all C1 passes) x 20 s.
# S1, S2: X config with N*, sequential.  S3a + S3b: the same, concurrently (load).  DS1 + DS2: D config with N*, concurrently.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1327; O=$R/audits/data/section-1327/out/runs
rm -rf $S; mkdir -p $S/new $S/reg $O
( cd $R && git archive HEAD -- . ":(exclude)audits" | tar -x -C $S/new ) && ( cd $S/new && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag $O/$tag; local t0=$(date +%s)
  ( cd $S/reg/$tag; nice -n 5 env CREM_CAPTURE_DUMP=1 "$@" > out.txt 2> err.txt; echo $? > rc.txt )
  cp $S/reg/$tag/rc.txt $O/$tag/; grep '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/capdump.txt; grep -v '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/summary.txt
  grep '^STEP1327' $S/reg/$tag/err.txt > $O/$tag/steps.txt; grep -v '^STEP1327' $S/reg/$tag/err.txt > $O/$tag/err.txt
  echo "run $tag rc $(cat $O/$tag/rc.txt) $(( $(date +%s) - t0 )) s $(date +%T)"; }
E=$S/new/crem_interactions
X="--mode statistical --phenomenon 5 --runs 20 --seed 551"
D="--mode statistical --phenomenon 5 --runs 50 --seed 551"
run K1 $E $D
run C1 CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_STEP_BUDGET=1000000000000 $E $X
N=$(python3 -B -c "
import re
s = w = 0.0
for l in open('$O/C1/steps.txt'):
    s += float(re.search(r'steps=(\S+)', l).group(1)); w += float(re.search(r'wall=(\S+)', l).group(1))
print(int(float('%.2g' % (s / w * 20.0))))")
echo "Nstar $N $(date +%T)"; echo $N > $O/nstar.txt
run S1 CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_STEP_BUDGET=$N $E $X
run S2 CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_STEP_BUDGET=$N $E $X
run S3a CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_STEP_BUDGET=$N $E $X & run S3b CREM_FIXED_IMPACT_SIGMA=1 CREM_INTERACTION_STEP_BUDGET=$N $E $X & wait
run DS1 CREM_INTERACTION_STEP_BUDGET=$N $E $D & run DS2 CREM_INTERACTION_STEP_BUDGET=$N $E $D & wait
echo "ALLDONE $(date +%T)"
