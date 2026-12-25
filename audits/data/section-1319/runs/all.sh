#!/bin/bash
# Audit 1319: experiment 5 passes of the 1313 setting with parts of the retarded spin sector replaced by their instantaneous
# forms (CREM_SPIN_PART_INSTANT, audit 832; global in retardedExternalForces).  Engine of HEAD, unchanged, built in scratch.
# e+e-, --interaction-energy-ev 0.25, sigma 0, b fixed 30 / 60 pm, CREM_NO_FORCED_CAPTURE=1, CREM_CAPTURE_DUMP=1, 20 events,
# seed 1310.  Variants: N (none), Mq, qM, MM, T, ALL (Mq,qM,MM,T).
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1319; O=$R/audits/data/section-1319/out/runs
rm -rf $S; mkdir -p $S/new $S/reg $O
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD silnik"; exit 1; }
echo "build $(date +%T)"
B="CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1"
P="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1310"
for b in 30 60; do
  for v in N Mq qM MM T ALL; do
    t=${v}_b$b; mkdir -p $S/reg/$t $O/$t
    case $v in N) X="";; ALL) X="CREM_SPIN_PART_INSTANT=Mq,qM,MM,T";; *) X="CREM_SPIN_PART_INSTANT=$v";; esac
    ( cd $S/reg/$t; nice -n 5 env $B $X CREM_FIXED_IMPACT_PM=$b $S/new/crem_interactions $P > out.txt 2> err.txt; echo $? > rc.txt )
    cp $S/reg/$t/rc.txt $O/$t/; grep '^CAPDUMP' $S/reg/$t/out.txt > $O/$t/capdump.txt
    echo "run $t rc $(cat $O/$t/rc.txt) $(date +%T)"
  done
done
echo "ALLDONE $(date +%T)"
