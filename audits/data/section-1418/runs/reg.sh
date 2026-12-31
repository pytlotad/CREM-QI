#!/bin/bash
# audit 1418: regression old (28657c50 = prereg commit, code before 1418) / new (HEAD), -P 1, as in 1411; then the probe runs (run.sh).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1418; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1418/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1418; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 28657c50 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
echo "build $(date +%T)"
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag
  ( cd $R/reg/$v/$tag && /usr/bin/time -f "wall %e s" -o time.txt nice -n 5 $R/$v/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag $(date +%T)"; }
export -f one; export R
joblist(){ for v in old new; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
 echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"; done; }
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/new/$tag/$x || s=DIFF; done; echo "old vs new $tag $s"; done > $O/regression1418.txt
echo "regression $(date +%T)"
bash /home/teddy/Projekty/CREM-QI/audits/data/section-1418/runs/run.sh
echo ALLDONE
