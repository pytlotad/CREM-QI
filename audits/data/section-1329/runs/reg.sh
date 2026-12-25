#!/bin/bash
# audit 1329: regression old (9e641339 = code of 1328) / new (HEAD with 1329); runs one at a time (-P 1), 1037/1298 layout,
# then extra runs of the new engine: X1 + X2 concurrently (fixed-width mode), LEG (5Ps with CREM_INTERACTION_STEP_BUDGET=0), P5H (5H with explicit N 2000:
# STEP1327 lines).  Validation separately (val.sh, run by the author).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1329; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1329/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1329; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 9e641339 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
joblist(){ for v in old new; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
 echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$v/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/new/$tag/$x || s=DIFF; done; echo "old vs new $tag $s"; done > $O/regression1329.txt
ex(){ tag=$1; shift; mkdir -p $R/ex/$tag; ( cd $R/ex/$tag && nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "done ex $tag $(date +%T)"; }
N=$R/new/crem_interactions
ex X1 CREM_CAPTURE_DUMP=1 CREM_FIXED_IMPACT_SIGMA=1 $N --mode statistical --phenomenon 5 --runs 20 --seed 551 &
ex X2 CREM_CAPTURE_DUMP=1 CREM_FIXED_IMPACT_SIGMA=1 $N --mode statistical --phenomenon 5 --runs 20 --seed 551 & wait
ex LEG CREM_INTERACTION_STEP_BUDGET=0 $N --mode statistical --phenomenon 5 --runs 50 --seed 551
ex P5H CREM_INTERACTION_STEP_BUDGET=2000 $N --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron
mkdir -p $O/runs; for v in old new; do for tag in 5Ps 5H; do mkdir -p $O/runs/$v/$tag; cp $R/reg/$v/$tag/out.txt $R/reg/$v/$tag/err.txt $O/runs/$v/$tag/; done; done
for tag in X1 X2 LEG P5H; do mkdir -p $O/runs/ex/$tag; cp $R/ex/$tag/* $O/runs/ex/$tag/; done
echo DONE
