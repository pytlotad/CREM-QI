#!/bin/bash
# audit 1413: regression old (dc888c6d = code before 1413) / new without the switch, -P 1; then main runs with probe p1412r (copied from
# section-1412) on the new tree: hydrogen 2S with CREM_SKIP_TO_PHOTON_UNCAPPED=1 at 50 / 100 V/cm (F = 0 / F = 1, separate seeds), and
# hydrogen 2P without field with (P2on) and without (P2off) the switch; 64 runs each, BUDGET 1800 s, CREM_EMISSION_REACH=1, -P 3.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1413; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1413/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1413; mkdir -p $R/old $R/new $O/runs
( cd /home/teddy/Projekty/CREM-QI && git archive dc888c6d | tar -x -C $R/old --exclude=audits )
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1413/p1412r.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -march=native -I. p1412r.cpp -o p1412r $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
( cd $R/old && make -j3 crem_interactions >/dev/null 2>&1 ); ( cd $R/new && make -j3 crem_interactions >/dev/null 2>&1 )
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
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
for tag in 1 2 L2 5Ps 5H 6; do s=SAME; for x in out.txt err.txt; do cmp -s $R/reg/old/$tag/$x $R/reg/new/$tag/$x || s=DIFF; done; echo "old vs new $tag $s"; done > $O/regression1413.txt
echo "regression $(date +%T)"
job(){ tag=$1; E=$2; p=$3; sb=$4; lf=$5; sw=$6
  ( cd $O/runs && if [ "$sw" = 1 ]; then export CREM_SKIP_TO_PHOTON_UNCAPPED=1; fi
    env PAIR=proton,electron PHEN=$p QSPIN=1 NLEV=2 LFRAC=$lf EFIELD=$E BUDGET=1800 SEEDBASE=$sb CREM_EMISSION_REACH=1 \
      /usr/bin/time -f "wall %e s" -o $tag.time nice -n 5 $R/new/p1412r $(seq 0 63) > $tag.out 2> $tag.err ); echo "done $tag $(date +%T)"; }
export -f job; export O
printf '%s\n' "E50_p1 50 1 1413000 0.25 1" "E50_p2 50 2 1413100 0.25 1" "E100_p1 100 1 1413200 0.25 1" "E100_p2 100 2 1413300 0.25 1" \
  "P2on_p1 0 1 1413400 0.75 1" "P2on_p2 0 2 1413500 0.75 1" "P2off_p1 0 1 1413400 0.75 0" "P2off_p2 0 2 1413500 0.75 0" \
  | xargs -P 3 -L 1 bash -c 'ulimit -v 4000000; job "$@"' _
echo DONE
