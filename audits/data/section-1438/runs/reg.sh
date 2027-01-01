#!/bin/bash
# audit 1438: regression old (c494cfb1 = prereg commit) / new (HEAD = code commit) / new_leg (new + CREM_LEGACY_NUCLEAR_CUTOFF=1);
# sequential (xargs -P 1), nothing else running.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1438; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1438/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1438; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive c494cfb1 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
echo "build $(date +%T)"
CB="--mode statistical --runs 4 --seed 42"
joblist(){
 for v in old new; do
  echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
  echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
  echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
  echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
  echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
  echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"
  echo "$v 6mumu --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair muon,antimuon"
  echo "$v 6pp --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair proton,antiproton"
  echo "$v 7Ps $CB --phenomenon 7"
  echo "$v 7H $CB --phenomenon 7 --pair proton,electron"
  echo "$v 7mumu $CB --phenomenon 7 --pair muon,antimuon"
  echo "$v 7pp $CB --phenomenon 7 --pair proton,antiproton"
  echo "$v 7tt $CB --phenomenon 7 --pair tau,antitau"; done
 echo "new_leg 6mumu --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair muon,antimuon"
 echo "new_leg 6pp --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair proton,antiproton"
 for t in mumu:muon,antimuon pp:proton,antiproton tt:tau,antitau; do echo "new_leg 7${t%%:*} $CB --phenomenon 7 --pair ${t#*:}"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag; b=${v%%_*}
  if [ $v = new_leg ]; then export CREM_LEGACY_NUCLEAR_CUTOFF=1; else unset CREM_LEGACY_NUCLEAR_CUTOFF; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag rc $? $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
same(){ s=SAME; cmp -s $1/out.txt $2/out.txt || s=DIFF; cmp -s $1/err.txt $2/err.txt || s=DIFF; echo $s; }
{ for t in 1 2 L2 5Ps 5H 6 7Ps 7H; do echo "R1 old vs new $t $(same $R/reg/old/$t $R/reg/new/$t)"; done
  for t in 6mumu 6pp 7mumu 7pp 7tt; do echo "R2 old vs new_leg $t $(same $R/reg/old/$t $R/reg/new_leg/$t)"; done
  for t in 6mumu 6pp 7mumu 7pp 7tt; do echo "R4 old vs new $t $(same $R/reg/old/$t $R/reg/new/$t)"; done; } > $O/regression1438.txt
for v in old new new_leg; do for t in 6mumu 6pp 7Ps 7H 7mumu 7pp 7tt; do
  [ -f $R/reg/$v/$t/out.txt ] && cp $R/reg/$v/$t/out.txt $O/${v}_$t.txt; done; done
g++ -O2 -std=c++20 $(root-config --cflags) -I$R/new -I$R/new/modules /home/teddy/Projekty/CREM-QI/audits/data/section-1438/p1438.cpp -o $R/p1438 $(root-config --libs) \
  && $R/p1438 > $O/p1438.txt && CREM_LEGACY_NUCLEAR_CUTOFF=1 $R/p1438 > $O/p1438_leg.txt
echo ALLDONE
