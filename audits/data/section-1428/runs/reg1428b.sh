#!/bin/bash
# audit 1428b: jobs 1 and 2 of the 1428 regression, sequential (xargs -P 1), same binaries as 1428 (no rebuild).
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1428; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1428/out
ls -l $R/old/crem_interactions $R/new/crem_interactions || exit 1
mkdir -p $R/regb $O/b
joblist(){ for v in old new new_off; do
 echo "$v 1 --mode statistical --phenomenon 1 --runs 16 --seed 466"
 echo "$v 2 --mode statistical --phenomenon 2 --runs 16 --seed 466"; done; }
one(){ v=$1; tag=$2; shift 2; mkdir -p $R/regb/$v/$tag; b=${v%%_*}
  if [ $v = new_off ]; then export CREM_NO_LEPTON_GENERAL=1; else unset CREM_NO_LEPTON_GENERAL; fi
  ( cd $R/regb/$v/$tag && nice -n 5 $R/$b/crem_interactions "$@" > out.txt 2> err.txt ); echo "done $v $tag rc $? $(date +%T)"; }
export -f one; export R
joblist | xargs -P 1 -L 1 bash -c 'ulimit -v 4000000; one "$@"' _
for cmpv in new new_off; do for tag in 1 2; do s=SAME; for x in out.txt err.txt; do cmp -s $R/regb/old/$tag/$x $R/regb/$cmpv/$tag/$x || s=DIFF; done; echo "old vs $cmpv $tag $s"; done; done > $O/b/regression1428b.txt
for v in old new new_off; do for t in 1 2; do cp $R/regb/$v/$t/out.txt $O/b/${t}_$v.txt; done; done
echo ALLDONE
