#!/bin/bash
# audit 1409: probe p1409 on the new tree and regression old (28b447f8 = code before 1409) / new (HEAD with 1409, option unset);
# runs one at a time (-P 1), layout of 1330.  Validation separately (val.sh, run by the author).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1409; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1409/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1409; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 28b447f8 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1409/p1409.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -I. p1409.cpp -o p1409 $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
( cd $R/new && ./p1409 > $O/p1409.txt )
echo "probe $(date +%T)"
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
for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/new/$tag/$x || s=DIFF; done; echo "old vs new $tag $s"; done > $O/regression1409.txt
echo DONE
