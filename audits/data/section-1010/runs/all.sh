#!/bin/bash
# Audit 1010: build; production 2 (= 861 new), 5Ps default (= 1008 5Ps_ebk), 5Ps with CREM_CAPTURE_EBK_LEGACY=1 (= 861 new).
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s1010
rm -rf $S; mkdir -p $S
cd $R && rsync -a --exclude .git --exclude audits ./ $S/prod/ && ( cd $S/prod && make -j3 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD produkcja"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( ulimit -v 2500000; cd $S/reg/$tag; env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "prod $tag $(date +%T)"; }
run 2 $S/prod/crem_interactions --mode statistical --phenomenon 2 --runs 16 --seed 466
run 5Ps $S/prod/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run 5Ps_legacy CREM_CAPTURE_EBK_LEGACY=1 $S/prod/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
echo "ALLDONE $(date +%T)"
