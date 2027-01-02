#!/bin/bash
# Audit 1440: probe p1439 (unchanged) built from HEAD; Ps with CREM_SEPARATION_FLOOR_SCALE=1e-9, 16 runs, one process.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1440/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1440
mkdir -p $B $O
echo "build $(date +%T)" > $O/run1440.log
g++ -O2 -std=c++20 $(root-config --cflags) -I$ROOT -I$ROOT/modules $ROOT/audits/data/section-1439/p1439.cpp -o $B/p1439 $(root-config --libs) \
  2> $O/build1440.err || { echo "BUILD FAIL" >> $O/run1440.log; exit 1; }
git -C $ROOT rev-parse HEAD >> $O/run1440.log
( ulimit -v 4000000; CREM_SEPARATION_FLOOR_SCALE=1e-9 nice -n 5 $B/p1439 electron,positron 16 > $O/Ps_floor0.txt 2> $O/Ps_floor0.err )
echo "done Ps_floor0 rc $? $(date +%T)" >> $O/run1440.log
echo ALLDONE >> $O/run1440.log
