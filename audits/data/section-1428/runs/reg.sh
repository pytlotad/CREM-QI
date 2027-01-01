#!/bin/bash
# audit 1428: regression old (38822e33 = prereg commit, code before 1428) / new (HEAD) / new_off (HEAD, CREM_NO_LEPTON_GENERAL=1);
# 1387 layout + protonium (pp) and true tauonium (tt) jobs, xargs -P 2.  Then the probe p1428.  Validation separately (val.sh, author).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1428; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1428/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1428; mkdir -p $R/old $R/new $O
( cd /home/teddy/Projekty/CREM-QI && git archive 38822e33 | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
echo "build $(date +%T)"
joblist(){ for v in old new new_off; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"
 echo "$v L2 --mode statistical --phenomenon 2 --runs 16 --seed 466 --level 2"
 echo "$v 5Ps --mode statistical --phenomenon 5 --runs 50 --seed 551"
 echo "$v 5H --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,electron"
 echo "$v 6 --mode statistical --phenomenon 6 --runs 200 --seed 42"
 echo "$v 5mumu --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair muon,antimuon"
 echo "$v 6mumu --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair muon,antimuon"
 echo "$v 5pp --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair proton,antiproton"
 echo "$v 6pp --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair proton,antiproton"
 echo "$v 5tt --mode statistical --phenomenon 5 --runs 50 --seed 551 --pair tau,antitau"
 echo "$v 6tt --mode statistical --phenomenon 6 --runs 200 --seed 42 --pair tau,antitau"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/reg/$v/$tag; b=${v%%_*}
  if [ $v = new_off ]; then export CREM_NO_LEPTON_GENERAL=1; else unset CREM_NO_LEPTON_GENERAL; fi
  ( cd $R/reg/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag rc $? $(date +%T)"; }
export -f one; export R
joblist | xargs -P 2 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for cmpv in new new_off; do for tag in 1 2 L2 5Ps 5H 6 5mumu 6mumu 5pp 6pp 5tt 6tt; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/$cmpv/$tag/$x || s=DIFF; done; echo "old vs $cmpv $tag $s"; done; done > $O/regression1428.txt
for t in 6pp 6tt 6mumu 5pp 5tt; do for v in old new; do cp $R/reg/$v/$t/out.txt $O/${t}_$v.txt; done; done
g++ -O2 -std=c++17 -o $R/p1428 /home/teddy/Projekty/CREM-QI/audits/data/section-1428/p1428.cpp && $R/p1428 > $O/p1428.txt && CREM_NO_LEPTON_GENERAL=1 $R/p1428 > $O/p1428_off.txt
echo ALLDONE
