#!/bin/bash
# audit 1330: probe p1330 (new / EIDES / RZ 1.086) and regression old (6b2ff8c3 = code of 1329) / new (HEAD with 1330) / new_off
# (CREM_H_ZEMACH_EIDES=1); runs one at a time (-P 1), 1298 layout.  Validation separately (val.sh, run by the author).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1330; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1330/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1330; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 6b2ff8c3 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1330/p1330.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -I. p1330.cpp -o p1330 $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
( cd $R/new && ./p1330 > $O/p1330_new.txt; CREM_H_ZEMACH_EIDES=1 ./p1330 > $O/p1330_eides.txt; CREM_H_ZEMACH_RZ_FM=1.086 ./p1330 > $O/p1330_rz1086.txt )
echo "probe $(date +%T)"
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
joblist(){ for v in old new new_off; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
 echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag; b=${v%%_*}
  if [ $v = new_off ]; then export CREM_H_ZEMACH_EIDES=1; else unset CREM_H_ZEMACH_EIDES; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for cmpv in new new_off; do for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/$cmpv/$tag/$x || s=DIFF; done; echo "old vs $cmpv $tag $s"; done; done > $O/regression1330.txt
echo DONE
