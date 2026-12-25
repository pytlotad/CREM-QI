#!/bin/bash
# Audit 1314: share of photonless (spurious) bindings in default experiment 5 (e+e-, defaults: K 0,6 +- 0,4 eV, Rayleigh
# sigma_b 60 pm, forced capture estimator).  One build of HEAD 15286550 (no code change).  D: default, DN: CREM_NO_DIPOLE_FORCE=1;
# both CREM_CAPTURE_DUMP=1 (CAPDUMP = first pass, CAPDUMP2 = forced replay), 200 events, seed 1314.  Sequential, ulimit 4 GB.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1314; mkdir -p $S
rm -rf $S/new $S/reg; mkdir -p $S/new $S/reg
( cd $R && git archive 15286550 -- . ":(exclude)audits" | tar -x -C $S/new ) && ( cd $S/new && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run D CREM_CAPTURE_DUMP=1 $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 200 --seed 1314
run DN CREM_CAPTURE_DUMP=1 CREM_NO_DIPOLE_FORCE=1 $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 200 --seed 1314
O=$R/audits/data/section-1314/out/runs
for t in D DN; do mkdir -p $O/$t; cp $S/reg/$t/rc.txt $O/$t/; grep '^CAPDUMP' $S/reg/$t/out.txt > $O/$t/capdump.txt; grep -v '^CAPDUMP' $S/reg/$t/out.txt > $O/$t/summary.txt; done
echo "ALLDONE $(date +%T)"
