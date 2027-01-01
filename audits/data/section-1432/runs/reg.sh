#!/bin/bash
# audit 1432: regression old (9d35b786 = prereg commit) / new (HEAD = code commit); sequential (xargs -P 1), nothing else running.
# Default path of experiment 6 and the other jobs of 1428 (old, new); contact barrier: old "6 --contact-barrier", new "7"
# (+ new "6 --contact-barrier" for Ps, + new_el = new "7" with CREM_CONTACT_BARRIER_ELECTRON=1 for mumu, ppbar, tautau).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1432; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1432/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1432; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 9d35b786 | tar -x -C $R/old --exclude=audits )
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
  echo "$v 6pp --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair proton,antiproton"; done
 echo "old cbPs $CB --phenomenon 6 --contact-barrier"
 echo "new cbPs $CB --phenomenon 6 --contact-barrier"
 echo "new 7Ps $CB --phenomenon 7"
 echo "old cbH $CB --phenomenon 6 --contact-barrier --pair proton,electron"
 echo "new 7H $CB --phenomenon 7 --pair proton,electron"
 for p in mumu:muon,antimuon pp:proton,antiproton tt:tau,antitau; do t=${p%%:*}; q=${p#*:}
  echo "old cb$t $CB --phenomenon 6 --contact-barrier --pair $q"
  echo "new 7$t $CB --phenomenon 7 --pair $q"
  echo "new_el 7$t $CB --phenomenon 7 --pair $q"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag; b=${v%%_*}
  if [ $v = new_el ]; then export CREM_CONTACT_BARRIER_ELECTRON=1; else unset CREM_CONTACT_BARRIER_ELECTRON; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag rc $? $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
M='^Contact (barrier )?annihilation \(statistical experiment [67]'
same(){ a=$1; b=$2; mask=$3; s=SAME
  if [ "$mask" = 1 ]; then cmp -s <(grep -v -E "$M" $a/out.txt) <(grep -v -E "$M" $b/out.txt) || s=DIFF
  else cmp -s $a/out.txt $b/out.txt || s=DIFF; fi
  cmp -s $a/err.txt $b/err.txt || s=DIFF; echo $s; }
{ for t in 1 2 L2 5Ps 5H 6 6mumu 6pp; do echo "K1 old vs new $t $(same $R/reg/old/$t $R/reg/new/$t 0)"; done
  echo "K2 Ps old cb vs new cb $(same $R/reg/old/cbPs $R/reg/new/cbPs 1)"
  echo "K2 Ps old cb vs new 7 $(same $R/reg/old/cbPs $R/reg/new/7Ps 1)"
  echo "K2 H old cb vs new 7 $(same $R/reg/old/cbH $R/reg/new/7H 1)"
  for t in mumu pp tt; do
   echo "K2 $t old cb vs new_el 7 $(same $R/reg/old/cb$t $R/reg/new_el/7$t 1)"
   echo "K4 $t old cb vs new 7 $(same $R/reg/old/cb$t $R/reg/new/7$t 1)"; done; } > $O/regression1432.txt
for d in old/cbPs new/cbPs new/7Ps old/cbH new/7H old/cbmumu new/7mumu new_el/7mumu old/cbpp new/7pp new_el/7pp old/cbtt new/7tt new_el/7tt; do
  cp $R/reg/$d/out.txt $O/$(echo $d | tr / _).txt; done
g++ -O2 -std=c++20 $(root-config --cflags) -I$R/new -I$R/new/modules /home/teddy/Projekty/CREM-QI/audits/data/section-1432/p1432.cpp -o $R/p1432 $(root-config --libs) \
  && $R/p1432 > $O/p1432.txt && CREM_CONTACT_BARRIER_ELECTRON=1 $R/p1432 > $O/p1432_el.txt
echo ALLDONE
