#!/bin/bash
# audit 1414 (prereg1414.txt): probe p1412r (copy from section-1412) on HEAD, engine unchanged.  Sets:
#   C (no switch, 50 V/cm, idx 0-15 in chunks of 4), B (CREM_SKIP_TO_PHOTON_UNCAPPED=1, 50 V/cm, idx 0-255 in chunks of 64),
#   A (switch, seeds/settings of 1412: 100 / 200 V/cm, idx 0-63).  -P 3, one set chunk = one process.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1414; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1414/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1414; mkdir -p $R/new $O/runs
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R/new --exclude=audits )
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1414/p1412r.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -march=native -I. p1412r.cpp -o p1412r $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
job(){ tag=$1; E=$2; p=$3; sb=$4; sw=$5; a=$6; b=$7
  ( cd $O/runs && if [ "$sw" = 1 ]; then export CREM_SKIP_TO_PHOTON_UNCAPPED=1; fi
    env PAIR=proton,electron PHEN=$p QSPIN=1 NLEV=2 LFRAC=0.25 EFIELD=$E BUDGET=1800 SEEDBASE=$sb CREM_EMISSION_REACH=1 \
      /usr/bin/time -f "wall %e s" -o $tag.time nice -n 5 $R/new/p1412r $(seq $a $b) > $tag.out 2> $tag.err ); echo "done $tag $(date +%T)"; }
export -f job; export R O
{ for k in 0 1 2 3; do a=$((4*k)); b=$((4*k+3))
    echo "C_p1_$k 50 1 1414000 0 $a $b"; echo "C_p2_$k 50 2 1414500 0 $a $b"; done
  for k in 0 1 2 3; do a=$((64*k)); b=$((64*k+63))
    echo "B_p1_$k 50 1 1414000 1 $a $b"; echo "B_p2_$k 50 2 1414500 1 $a $b"; done
  echo "A100_p1 100 1 1412000 1 0 63"; echo "A100_p2 100 2 1412100 1 0 63"
  echo "A200_p1 200 1 1412200 1 0 63"; echo "A200_p2 200 2 1412300 1 0 63"; } \
  | xargs -P 3 -L 1 bash -c 'ulimit -v 4000000; job "$@"' _
echo DONE
