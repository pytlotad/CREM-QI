#!/bin/bash
# Audit 1310: energy balance of e+e- passes just above r*.  Old (635f56b6) and new (CREM_INTERACTION_TOLERANCE probe) builds.
# F: file control (phenomenon 5, 50 runs, seed 551, switches unset).  Scan: e+e- K_CM 0,5 eV, fixed b (CREM_FIXED_IMPACT_PM) 25 / 30 /
# 40 / 60 / 100 pm, sigma_b 100 pm for the geometry, CREM_NO_FORCED_CAPTURE=1, CREM_CAPTURE_DUMP=1, 20 events, seed 1310 (same
# dipole draws at every tolerance): T3 default (no override; 1e-3 depth 8), T5 tolerance 1e-5, T7 1e-7 (depth 14, retry 18), wall
# clock 300 s per event in T5/T7; R3: CREM_RETARDED_BETWEEN_PHOTONS=1 at default tolerance, b = 30 / 60 pm.  Sequential, ulimit 4 GB.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1310; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 635f56b6 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
B="CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1"
P="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1310"
for b in 25 30 40 60 100; do
  run T3_b$b $B CREM_FIXED_IMPACT_PM=$b $S/new/crem_interactions $P
  run T5_b$b $B CREM_FIXED_IMPACT_PM=$b CREM_INTERACTION_TOLERANCE=1e-5 CREM_INTERACTION_WALLCLOCK_S=300 $S/new/crem_interactions $P
  run T7_b$b $B CREM_FIXED_IMPACT_PM=$b CREM_INTERACTION_TOLERANCE=1e-7 CREM_INTERACTION_WALLCLOCK_S=300 $S/new/crem_interactions $P
done
for b in 30 60; do run R3_b$b $B CREM_FIXED_IMPACT_PM=$b CREM_RETARDED_BETWEEN_PHOTONS=1 $S/new/crem_interactions $P; done
O=$R/audits/data/section-1310/out/runs
for d in $S/reg/*; do t=$(basename $d); mkdir -p $O/$t; cp $d/rc.txt $O/$t/; grep '^CAPDUMP' $d/out.txt > $O/$t/capdump.txt; grep '^ACC1310' $d/err.txt > $O/$t/acc.txt; done
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
