#!/bin/bash
# Audit 1330, repeat of experiments 1 and 2 (old / new / new_off): first pass of new and new_off ran under CPU load (3 runs of 1335 alongside)
# and the second run of each seed was cut by the wall-clock budget (old ran on a free CPU).  Starts only after 1335 prints ALLDONE; xargs -P 1.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1330; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1330/out
L=/home/teddy/Projekty/CREM-QI/audits/data/section-1335/out/runs1335.log
while ! grep -q ALLDONE $L; do sleep 300; done; echo "start $(date +%T)"
one(){ v=$1; tag=$2; shift 2; d=$R/rerun/$v/$tag; mkdir -p $d; b=${v%%_*}
  if [ $v = new_off ]; then export CREM_H_ZEMACH_EIDES=1; else unset CREM_H_ZEMACH_EIDES; fi
  ( cd $d && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
for v in old new new_off; do echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"; echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"; done |
  xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for cmpv in new new_off; do for tag in 1 2; do s=SAME; for x in out.txt err.txt; do cmp -s $R/rerun/old/$tag/$x $R/rerun/$cmpv/$tag/$x || s=DIFF; done; echo "old vs $cmpv $tag $s"; done; done > $O/regression1330_rerun12.txt
for v in old new new_off; do for tag in 1 2; do echo "$v $tag $(grep -h 'usable trajectories' $R/rerun/$v/$tag/out.txt | head -1)"; done; done >> $O/regression1330_rerun12.txt
echo DONE
