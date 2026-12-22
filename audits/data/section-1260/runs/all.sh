#!/bin/bash
# Audit 1260: old (d64992d0) and new (CREM_CAPTURE_PHASE print) builds of crem_interactions; F: file control (phenomenon 5, 50 runs, seed 551);
# A: new with CREM_CAPTURE_PHASE=1 (200 runs, seed 1260).  Sequential, ulimit 4 GB.  Scratchpad copies; distributions/ restored by the caller.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1260; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive d64992d0 | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run A CREM_CAPTURE_PHASE=1 $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 200 --seed 1260
echo "ALLDONE $(date +%T)"
