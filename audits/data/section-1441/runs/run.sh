#!/bin/bash
# Audit 1441: copy of HEAD, patch1441.py on the copy, probe p1439 (1439, unchanged); states one after another, N = 16.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1441/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1441
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1441; mkdir -p $B/src $O
echo "build $(date +%T)" > $O/run1441.log
( cd $ROOT && git archive HEAD | tar -x -C $B/src --exclude=audits )
git -C $ROOT rev-parse HEAD >> $O/run1441.log
python3 -B $ROOT/audits/data/section-1441/runs/patch1441.py $B/src/modules >> $O/run1441.log || exit 1
g++ -O2 -std=c++20 $(root-config --cflags) -I$B/src -I$B/src/modules $ROOT/audits/data/section-1439/p1439.cpp -o $B/p1439 $(root-config --libs) \
  2> $O/build1441.err || { echo "BUILD FAIL" >> $O/run1441.log; exit 1; }
run() { ( ulimit -v 4000000; unset X1441; [ -n "$2" ] && export X1441=$2; nice -n 5 $B/p1439 $3 16 > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1441.log; }
run G_mumu "" muon,antimuon
run L_mumu loop muon,antimuon
run L_tt loop tau,antitau
run Z_Ps zero electron,positron
echo ALLDONE >> $O/run1441.log
