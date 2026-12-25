#!/bin/bash
# Audit 1320: impact of the instantaneous Thomas part (CREM_SPIN_PART_INSTANT=T, audit 832; global) on default experiment 5
# (e+e-, defaults as in 1314), and of all spin parts instantaneous.  Engine of HEAD, unchanged, built in scratch; runs in scratch
# (plots land in scratch, not in distributions/).  D: default, T, ALL; CREM_CAPTURE_DUMP=1, 200 events, seed 1314.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1320; O=$R/audits/data/section-1320/out/runs
rm -rf $S; mkdir -p $S/new $S/reg $O
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD silnik"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag $O/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt )
  cp $S/reg/$tag/rc.txt $O/$tag/; grep '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/capdump.txt; grep -v '^CAPDUMP' $S/reg/$tag/out.txt > $O/$tag/summary.txt
  echo "run $tag rc $(cat $O/$tag/rc.txt) $(date +%T)"; }
P="--mode statistical --phenomenon 5 --runs 200 --seed 1314"
run D CREM_CAPTURE_DUMP=1 $S/new/crem_interactions $P
run T CREM_CAPTURE_DUMP=1 CREM_SPIN_PART_INSTANT=T $S/new/crem_interactions $P
run ALL CREM_CAPTURE_DUMP=1 CREM_SPIN_PART_INSTANT=Mq,qM,MM,T $S/new/crem_interactions $P
echo "ALLDONE $(date +%T)"
