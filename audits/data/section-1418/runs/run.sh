#!/bin/bash
# audit 1418 (prereg1418.txt): probe p1418r on the new tree of reg.sh (r1418/new); 6 cells x 16 runs, seeds of the 1414 runs, switch on, -P 3.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1418; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1418/out
mkdir -p $O/runs
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1418/p1418r.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -march=native -I. p1418r.cpp -o p1418r $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
job(){ tag=$1; E=$2; p=$3; sb=$4
  ( cd $O/runs && export CREM_SKIP_TO_PHOTON_UNCAPPED=1
    env PAIR=proton,electron PHEN=$p QSPIN=1 NLEV=2 LFRAC=0.25 EFIELD=$E BUDGET=1800 SEEDBASE=$sb CREM_EMISSION_REACH=1 \
      /usr/bin/time -f "wall %e s" -o $tag.time nice -n 5 $R/new/p1418r $(seq 0 15) > $tag.out 2> $tag.err ); echo "done $tag $(date +%T)"; }
export -f job; export R O
{ echo "S50_p1 50 1 1414000"; echo "S50_p2 50 2 1414500"; echo "S100_p1 100 1 1412000"; echo "S100_p2 100 2 1412100"
  echo "S200_p1 200 1 1412200"; echo "S200_p2 200 2 1412300"; } | xargs -P 3 -L 1 bash -c 'ulimit -v 4000000; job "$@"' _
echo DONE
