#!/bin/bash
# audit 1387 rerun after self-test print fix: rebuild new, rerun 6 and 6mumu (new, new_off), compare to old
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1387
( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 ) || exit 1
for v in new new_off; do for tag in 6 6mumu; do
  d=$R/reg2/$v/$tag; mkdir -p $d
  if [ $v = new_off ]; then export CREM_NO_MUMU_EE=1; else unset CREM_NO_MUMU_EE; fi
  if [ $tag = 6 ]; then a="--mode statistical --phenomenon 6 --runs 200 --seed 42"; else a="--mode statistical --phenomenon 6 --runs 200 --seed 42 --pair muon,antimuon"; fi
  ( cd $d && nice -n 5 $R/new/crem_interactions $a > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"
done; done
for v in new new_off; do for tag in 6 6mumu; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg2/$v/$tag/$x || s=DIFF; done; echo "old vs $v(fix) $tag $s"; done; done > $R/regression1387_fix.txt
echo DONE
