#!/bin/bash
# Audit 1318: (A) the static probe p1317 (section-1317, unchanged) with coarse analytic histories NH = 4..256 at s = 1, 2, 4,
# 22 spin configurations, N = 401; (B) node density of the engine's real history: one event of the 1313 setting (e+e-,
# --interaction-energy-ev 0.25, b fixed 30 / 60 pm, seed 1310, CREM_NO_FORCED_CAPTURE=1), one process per threshold of
# CREM_DUMP_BELOW_R (first step starting below r), read by d1318.  Engine of HEAD built in scratch, unchanged.
set -u; export LC_ALL=C
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1318; D=$R/audits/data/section-1318; O=$D/out
rm -rf $S; mkdir -p $S/new $S/reg $O
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD silnik"; exit 1; }
g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules $R/audits/data/section-1317/p1317.cpp -o $S/p1317 $(root-config --libs) 2>/dev/null || { echo "BLAD p1317"; exit 1; }
g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules $D/d1318.cpp -o $S/d1318 $(root-config --libs) 2>/dev/null || { echo "BLAD d1318"; exit 1; }
echo "build $(date +%T)"
# (B) dumps
: > $O/dump1318.txt
P="--mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 1 --seed 1310"
for spec in 30:10e-12 30:3e-12 30:1e-12 30:5e-13 30:3.5e-13 60:10e-12 60:3e-12 60:1.5e-12 60:1.3e-12; do
  b=${spec%%:*}; rr=${spec##*:}; t=b${b}_r$rr; mkdir -p $S/reg/$t
  ( cd $S/reg/$t; ulimit -v 4000000; nice -n 5 env CREM_NO_FORCED_CAPTURE=1 CREM_FIXED_IMPACT_PM=$b CREM_DUMP_BELOW_R=$rr CREM_DUMP_FAIL=$S/reg/$t/dump.bin $S/new/crem_interactions $P > out.txt 2> err.txt; echo $? > rc.txt )
  if [ -s $S/reg/$t/dump.bin ]; then echo "b $b thr $rr $($S/d1318 $S/reg/$t/dump.bin)" >> $O/dump1318.txt; else echo "b $b thr $rr NODUMP rc $(cat $S/reg/$t/rc.txt)" >> $O/dump1318.txt; fi
  echo "dump $t $(date +%T)"
done
# (A) coarse analytic histories
ulimit -v 2500000
: > $O/coarse1318.txt
for s in 1 2 4; do for nh in 4 8 16 32 64 128 256; do for c in $(seq 0 21); do nice -n 5 $S/p1317 $s $c 401 $nh >> $O/coarse1318.txt || echo "FAIL $s $nh $c"; done; done; echo "s $s $(date +%T)"; done
echo "ALLDONE $(date +%T)"
