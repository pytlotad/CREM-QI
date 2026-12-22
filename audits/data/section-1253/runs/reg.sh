#!/bin/bash
# audit 1253: regression old (3a2540d7 = code of 1252) / new (tree with 1253) / new_off (CREM_NO_MU_HFS_QED=1); 1037 layout,
# runs one at a time (xargs -P 1; a first attempt with -P 3 gave load-dependent censoring, see UZUPELNIENIE).  Validation separately (val.sh, run by the author).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1253
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1253/old /tmp/claude-1000/s/069245006898/scratchpad/r1253/new /tmp/claude-1000/s/069245006898/scratchpad/r1253/reg; mkdir -p $R/old $R/new
( cd /home/teddy/Projekty/CREM-QI && git archive 3a2540d7 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git ls-files -z | grep -zv '^audits/' | tar --null -T - -c | tar -x -C $R/new )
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
  if [ $v = new_off ]; then export CREM_NO_MU_HFS_QED=1; else unset CREM_NO_MU_HFS_QED; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for cmpv in new new_off; do for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/$cmpv/$tag/$x || s=DIFF; done; echo "old vs $cmpv $tag $s"; done; done > $R/regression1253.txt
echo DONE
