#!/bin/bash
# audit 1412: probe p1412r (p1411r + calibrationSeconds / calibrationOutcome, SEEDBASE) on HEAD (engine = ff6d6d7d), hydrogen 2S,
# F = 0 (PHEN 1) / F = 1 (PHEN 2) with separate seeds, E 100 / 200 V/cm, 64 runs each, BUDGET 1800 s, Poisson, CREM_EMISSION_REACH=1; -P 3.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1412; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1412/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1412; mkdir -p $R/new $O/runs
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1412/p1412r.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -march=native -I. p1412r.cpp -o p1412r $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
job(){ tag=$1; E=$2; p=$3; sb=$4
  ( cd $O/runs && env PAIR=proton,electron PHEN=$p QSPIN=1 NLEV=2 LFRAC=0.25 EFIELD=$E BUDGET=1800 SEEDBASE=$sb CREM_EMISSION_REACH=1 \
      /usr/bin/time -f "wall %e s" -o $tag.time nice -n 5 $R/new/p1412r $(seq 0 63) > $tag.out 2> $tag.err ); echo "done $tag $(date +%T)"; }
export -f job; export R O
printf '%s\n' "E100_p1 100 1 1412000" "E100_p2 100 2 1412100" "E200_p1 200 1 1412200" "E200_p2 200 2 1412300" \
  | xargs -P 3 -L 1 bash -c 'ulimit -v 4000000; job "$@"' _
echo DONE
