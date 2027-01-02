#!/bin/bash
# Audit 1439: build probe p1439 from HEAD engine headers; 7 pairs one after another (one pair = one process), N = 16.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1439/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1439
mkdir -p $B $O
echo "build $(date +%T)" > $O/run1439.log
g++ -O2 -std=c++20 $(root-config --cflags) -I$ROOT -I$ROOT/modules $ROOT/audits/data/section-1439/p1439.cpp -o $B/p1439 $(root-config --libs) \
  2> $O/build1439.err || { echo "BUILD FAIL" >> $O/run1439.log; exit 1; }
git -C $ROOT rev-parse HEAD >> $O/run1439.log
run() { ( ulimit -v 4000000; nice -n 5 $B/p1439 $2 16 > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1439.log; }
run Ps electron,positron
run mumu muon,antimuon
run tt tau,antitau
run pp proton,antiproton
run H proton,electron
run Mu antimuon,electron
run muH proton,muon
echo ALLDONE >> $O/run1439.log
