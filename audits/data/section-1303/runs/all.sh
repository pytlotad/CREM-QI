#!/bin/bash
# Audit 1303: old (3e47c9df) and new (CREM_FIXED_IMPACT_PM) builds of crem_interactions; F: file control (phenomenon 5, 50 runs,
# seed 551, switch unset); P: e- at K_CM of a 1 eV electron on a resting target, b = 100 pm fixed, Poisson photons
# (CREM_NO_FORCED_CAPTURE=1), 20 events per pair, seed 1303.  Sequential, ulimit 4 GB.  Scratchpad copies; distributions/ checked by the caller.
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1303; mkdir -p $S
rm -rf $S/old $S/new $S/reg; mkdir -p $S/old $S/new $S/reg
( cd $R && git archive 3e47c9df -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
cd $R && rsync -a --exclude .git --exclude audits ./ $S/new/ && ( cd $S/new && rm -f crem_interactions && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
P="CREM_FIXED_IMPACT_PM=100 CREM_NO_FORCED_CAPTURE=1 CREM_CAPTURE_DUMP=1 CREM_DEBUG_PHOTON5=1"
run P_pos $P $S/new/crem_interactions --mode statistical --phenomenon 5 --pair electron,positron --interaction-energy-ev 0.25 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1303
run P_amu $P $S/new/crem_interactions --mode statistical --phenomenon 5 --pair electron,antimuon --interaction-energy-ev 0.874184 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1303
run P_pro $P $S/new/crem_interactions --mode statistical --phenomenon 5 --pair electron,proton --interaction-energy-ev 0.954910 --interaction-energy-sigma-ev 0 --interaction-bsigma-pm 100 --runs 20 --seed 1303
mkdir -p $R/audits/data/section-1303/out/runs
for t in F_old F_new P_pos P_amu P_pro; do mkdir -p $R/audits/data/section-1303/out/runs/$t; cp $S/reg/$t/rc.txt $R/audits/data/section-1303/out/runs/$t/; done
for t in P_pos P_amu P_pro; do cp $S/reg/$t/out.txt $S/reg/$t/err.txt $R/audits/data/section-1303/out/runs/$t/; done
cmp -s $S/reg/F_old/out.txt $S/reg/F_new/out.txt && cmp -s $S/reg/F_old/err.txt $S/reg/F_new/err.txt && echo "F BAJTOWO TAK" || echo "F BAJTOWO NIE"
echo "ALLDONE $(date +%T)"
