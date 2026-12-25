#!/bin/bash
# Audit 1322: description of the audit 551 beam in experiment 5 (print only).  File control (rule 707): old = 6c096b41, new =
# HEAD; phenomenon 5, 50 runs, seed 551 (default: only the two header lines may differ), and the same with
# CREM_FIXED_IMPACT_SIGMA=1, 20 runs (configured width in use: bytewise identical).  Runs in scratch (plots stay there).
set -u; export LC_ALL=C; ulimit -v 4000000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1322; O=$R/audits/data/section-1322/out
rm -rf $S; mkdir -p $S/old $S/new $S/reg $O
( cd $R && git archive 6c096b41 -- . ":(exclude)audits" | tar -x -C $S/old ) && ( cd $S/old && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD stary"; exit 1; }
( cd $R && git archive HEAD -- . ":(exclude)audits" | tar -x -C $S/new ) && ( cd $S/new && make -j2 crem_interactions >/dev/null 2>&1 ) || { echo "BLAD nowy"; exit 1; }
echo "build $(date +%T)"
run() { tag=$1; shift; mkdir -p $S/reg/$tag; ( cd $S/reg/$tag; nice -n 5 env "$@" > out.txt 2> err.txt; echo $? > rc.txt ); echo "run $tag rc $(cat $S/reg/$tag/rc.txt) $(date +%T)"; }
run F_old $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run F_new $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 50 --seed 551
run X_old CREM_FIXED_IMPACT_SIGMA=1 $S/old/crem_interactions --mode statistical --phenomenon 5 --runs 20 --seed 551
run X_new CREM_FIXED_IMPACT_SIGMA=1 $S/new/crem_interactions --mode statistical --phenomenon 5 --runs 20 --seed 551
for t in F X; do
  diff $S/reg/${t}_old/out.txt $S/reg/${t}_new/out.txt > $O/diff_${t}_out.txt; echo "$t out diff lines: $(grep -c '^[<>]' $O/diff_${t}_out.txt)"
  cmp -s $S/reg/${t}_old/err.txt $S/reg/${t}_new/err.txt && echo "$t err BAJTOWO TAK" || echo "$t err BAJTOWO NIE"
done
grep -h "Interaction experiment\|Start/escape" $S/reg/F_new/out.txt > $O/header_F_new.txt
echo "ALLDONE $(date +%T)"
