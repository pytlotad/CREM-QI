#!/bin/bash
# audit 1387: regression old (4226f7eb = code of 1386) / new (tree with 1387) / new_off (CREM_NO_MUMU_EE=1); 1290 layout + two mu+ mu- jobs
# (5mumu, 6mumu), runs one at a time (xargs -P 1).  Validation separately (val.sh, run by the author).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1387
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1387/old /tmp/claude-1000/s/069245006898/scratchpad/r1387/new /tmp/claude-1000/s/069245006898/scratchpad/r1387/reg; mkdir -p $R/old $R/new
( cd /home/teddy/Projekty/CREM-QI && git archive 4226f7eb | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git ls-files -z | grep -zv '^audits/' | tar --null -T - -c | tar -x -C $R/new )
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
joblist(){ for v in old new new_off; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
 echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"
 echo "$v 5mumu --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair muon,antimuon"
 echo "$v 6mumu --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair muon,antimuon"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag; b=${v%%_*}
  if [ $v = new_off ]; then export CREM_NO_MUMU_EE=1; else unset CREM_NO_MUMU_EE; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for cmpv in new new_off; do for tag in 1 2 L2 5Ps 5H 6 5mumu 6mumu; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/$cmpv/$tag/$x || s=DIFF; done; echo "old vs $cmpv $tag $s"; done; done > $R/regression1387.txt
echo DONE
