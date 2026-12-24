#!/bin/bash
# Audit 1307: old (90ad1c15) and new (CREM_INFLIGHT_BORN print) builds of crem_interactions; F: file control (phenomenon 5,
# 50 runs, seed 551, switch unset); A: e+e- at K_CM 0,5 / 1 / 5 eV (equal head-on beams 0,25 / 0,5 / 2,5 eV, sigma 0), Rayleigh b with
# fixed sigma_b 300 / 220 / 100 pm (CREM_NO_FORCED_CAPTURE=1), 200 events each, seed 1306 (same events as 1306).  Sequential, ulimit 4 GB.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1307; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 90ad1c15 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
P="CREM_INFLIGHT_ANNIHILATION=1 CREM_INFLIGHT_BORN=1 CREM_NO_FORCED_CAPTURE=1"
run A05 $P $S/new/crem_interactions --mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 300 --runs 200 --seed 1306
run A10 $P $S/new/crem_interactions --mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.5 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 220 --runs 200 --seed 1306
run A50 $P $S/new/crem_interactions --mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 2.5 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 200 --seed 1306
mkdir -p $R/audits/data/section-1307/out/runs
for t in F_old F_new A05 A10 A50; do mkdir -p $R/audits/data/section-1307/out/runs/$t; cp $S/reg/$t/rc.txt $R/audits/data/section-1307/out/runs/$t/; done
for t in A05 A10 A50; do grep '^INFLIGHT130[67]' $S/reg/$t/err.txt > $R/audits/data/section-1307/out/runs/$t/inflight.txt; grep -c 'Scattering\|Collision' $S/reg/$t/out.txt > /dev/null; tail -40 $S/reg/$t/out.txt > $R/audits/data/section-1307/out/runs/$t/out_tail.txt; done
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
