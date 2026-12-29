#!/bin/bash
# audit 1411, main runs (after the regression of reg.sh; the crem_interactions main runs of reg.sh fail -- experiments 1 / 2 refuse
# proton + electron): probe p1411r on the new tree, hydrogen 2S (NLEV 2, LFRAC 0.25 = L hbar/2), F = 0 (PHEN 1) / F = 1 (PHEN 2), QSPIN 1,
# EFIELD 0 (4 runs) / 50 / 100 V/cm (64 runs), Poisson emission, BUDGET 900 s per run, CREM_EMISSION_REACH=1 (print only); -P 2.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1411; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1411/out
cp /home/teddy/Projekty/CREM-QI/audits/data/section-1411/p1411r.cpp $R/new/
( cd $R/new && g++ -std=c++17 -O2 -march=native -I. p1411r.cpp -o p1411r $(root-config --cflags --libs) ) || { echo "BLAD sondy"; exit 1; }
mkdir -p $O/runs2
job(){ tag=$1; E=$2; p=$3; n=$4
  ( cd $O/runs2 && env PAIR=proton,electron PHEN=$p QSPIN=1 NLEV=2 LFRAC=0.25 EFIELD=$E BUDGET=900 CREM_EMISSION_REACH=1 \
      /usr/bin/time -f "wall %e s" -o $tag.time nice -n 5 $R/new/p1411r $(seq 0 $((n-1))) > $tag.out 2> $tag.err ); echo "done $tag $(date +%T)"; }
export -f job; export R O
printf '%s\n' "Z_p1 0 1 4" "Z_p2 0 2 4" "S50_p1 50 1 64" "S50_p2 50 2 64" "S100_p1 100 1 64" "S100_p2 100 2 64" \
  | xargs -P 2 -L 1 bash -c 'ulimit -v 4000000; job "$@"' _
echo DONE
