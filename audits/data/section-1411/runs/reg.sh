#!/bin/bash
# audit 1411: probe p1411 on the new tree; pilot (1 run, timing only); regression old (2894463d = code before 1411) / new, -P 1;
# main runs hydrogen 2S in a static field (F = 0: --phenomenon 1, F = 1: --phenomenon 2), 50 and 100 V/cm, 64 runs each, and the
# zero-field control (4 runs each), one process at a time.  CREM_EMISSION_REACH=1 prints every photon (print only).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1411; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1411/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1411; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 2894463d | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1411/p1411.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -I. p1411.cpp -o p1411 $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
( cd $R/new && ./p1411 > $O/p1411.txt )
echo "probe $(date +%T)"
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
H2S="--mode statistical --pair proton,electron --level 2 --orbital-l 0"
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag
  ( cd $R/reg/$v/$tag && /usr/bin/time -f "wall %e s" -o time.txt nice -n 5 $R/$v/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
# pilot: timing only, not analysed
CREM_EMISSION_REACH=1 one new pilot $H2S --phenomenon 1 --runs 1 --seed 1411 --external-electric-field 100
echo "pilot $(cat $R/reg/new/pilot/time.txt)"
joblist(){ for v in old new; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
 echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"; done; }
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/new/$tag/$x || s=DIFF; done; echo "old vs new $tag $s"; done > $O/regression1411.txt
echo "regression $(date +%T)"
export CREM_EMISSION_REACH=1
for p in 1 2; do one new Z_p$p $H2S --phenomenon $p --runs 4 --seed 1411; done
for E in 50 100; do for p in 1 2; do one new S${E}_p$p $H2S --phenomenon $p --runs 64 --seed 1411 --external-electric-field $E; done; done
mkdir -p $O/runs; for d in $R/reg/new/pilot $R/reg/new/Z_p* $R/reg/new/S*; do mkdir -p $O/runs/$(basename $d); cp $d/out.txt $d/err.txt $d/time.txt $O/runs/$(basename $d)/; done
echo DONE
