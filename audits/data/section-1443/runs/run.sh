#!/bin/bash
# Audit 1443: copy of HEAD, patch1443.py on the copy, probe p1439 (1439, unchanged); states one after another, N = 16.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1443/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1443
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1443; mkdir -p $B/src $O
echo "build $(date +%T)" > $O/run1443.log
( cd $ROOT && git archive HEAD | tar -x -C $B/src --exclude=audits )
git -C $ROOT rev-parse HEAD >> $O/run1443.log
python3 -B $ROOT/audits/data/section-1443/runs/patch1443.py $B/src/modules >> $O/run1443.log || exit 1
g++ -O2 -std=c++20 $(root-config --cflags) -I$B/src -I$B/src/modules $ROOT/audits/data/section-1439/p1439.cpp -o $B/p1439 $(root-config --libs) \
  2> $O/build1443.err || { echo "BUILD FAIL" >> $O/run1443.log; exit 1; }
run() { ( ulimit -v 4000000; unset X1443; [ -n "$2" ] && export X1443=$2; nice -n 5 $B/p1439 $3 16 > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1443.log; }
run G_mumu "" muon,antimuon
run F_mumu 1 muon,antimuon
run F_tt 1 tau,antitau
echo ALLDONE >> $O/run1443.log
