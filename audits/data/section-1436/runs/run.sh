#!/bin/bash
# Audit 1436: build p1436 from HEAD headers, run D (own g) and M (muon g) for Ps, one after another.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1436/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1436
mkdir -p $B $O
echo "start $(date +%T) $(git -C $ROOT rev-parse HEAD)" > $O/run1436.log
g++ -O2 -std=c++20 $(root-config --cflags) -I$ROOT -I$ROOT/modules $ROOT/audits/data/section-1436/p1436.cpp -o $B/p1436 $(root-config --libs) \
  2> $O/build1436.err || { echo "BUILD FAIL" >> $O/run1436.log; exit 1; }
echo "build $(date +%T)" >> $O/run1436.log
run() { ( ulimit -v 4000000; nice -n 5 $B/p1436 electron,positron $2 > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1436.log; }
run D_Ps_ownG 2.00231930436092
run M_Ps_muonG 2.00233184123
echo ALLDONE >> $O/run1436.log
