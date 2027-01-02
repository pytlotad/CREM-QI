#!/bin/bash
# audit 1444: regression old (a2fbbd91 = prereg commit) / new (HEAD = code commit) / new_leg (new + CREM_LEGACY_PS_MAGNETIC_LOOP=1);
# sequential (xargs -P 1), nothing else running.  Then probe p1439 (Ps, 16 runs) on new and new_leg.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1444; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1444/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1444; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive a2fbbd91 | tar -x -C $R/old --exclude=audits )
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
 echo "new_leg 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "new_leg 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "new_leg L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "new_leg 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "new_leg 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"
 echo "new_leg 7Ps $CB --phenomenon 7"; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag; b=${v%%_*}
  if [ $v = new_leg ]; then export CREM_LEGACY_PS_MAGNETIC_LOOP=1; else unset CREM_LEGACY_PS_MAGNETIC_LOOP; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag rc $? $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
same(){ s=SAME; cmp -s $1/out.txt $2/out.txt || s=DIFF; cmp -s $1/err.txt $2/err.txt || s=DIFF; echo $s; }
{ for t in 5H 6mumu 6pp 7H 7mumu 7pp 7tt; do echo "R1 old vs new $t $(same $R/reg/old/$t $R/reg/new/$t)"; done
  for t in 1 2 L2 5Ps 6 7Ps; do echo "R2 old vs new_leg $t $(same $R/reg/old/$t $R/reg/new_leg/$t)"; done
  for t in 1 2 L2 5Ps 6 7Ps; do echo "R4 old vs new $t $(same $R/reg/old/$t $R/reg/new/$t)"; done; } > $O/regression1444.txt
for v in old new new_leg; do for t in 1 2 L2 5Ps 6 7Ps; do
  [ -f $R/reg/$v/$t/out.txt ] && cp $R/reg/$v/$t/out.txt $O/${v}_$t.txt; done; done
g++ -O2 -std=c++20 $(root-config --cflags) -I$R/new -I$R/new/modules /home/teddy/Projekty/CREM-QI/audits/data/section-1439/p1439.cpp -o $R/p1439 $(root-config --libs) \
  && { ( nice -n 5 $R/p1439 electron,positron 16 > $O/probe_new.txt 2> $O/probe_new.err ); echo "done probe_new rc $? $(date +%T)";
       ( CREM_LEGACY_PS_MAGNETIC_LOOP=1 nice -n 5 $R/p1439 electron,positron 16 > $O/probe_leg.txt 2> $O/probe_leg.err ); echo "done probe_leg rc $? $(date +%T)"; }
echo ALLDONE
