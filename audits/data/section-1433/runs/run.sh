#!/bin/bash
# Audit 1433: build probe p1433 from HEAD engine headers, run states A, B, C one after another (one state = one process).
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1433/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1433
mkdir -p $B $O
echo "build $(date +%T)" > $O/run1433.log
g++ -O2 -std=c++20 $(root-config --cflags) -I$ROOT -I$ROOT/modules $ROOT/audits/data/section-1433/p1433.cpp -o $B/p1433 $(root-config --libs) \
  2> $O/build1433.err || { echo "BUILD FAIL" >> $O/run1433.log; exit 1; }
git -C $ROOT rev-parse HEAD >> $O/run1433.log
run() { ( ulimit -v 4000000; nice -n 5 env $2 $B/p1433 $3 > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1433.log; }
run A_Ps "X1433=1" electron,positron
run B_mumu "X1433=1" muon,antimuon
run C_Ps_floor0 "CREM_SEPARATION_FLOOR_SCALE=1e-9" electron,positron
echo ALLDONE >> $O/run1433.log
