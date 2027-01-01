#!/bin/bash
# Audit 1437: two patched COPIES of modules/ (K1: LW cutoff + 5 derivative steps; K2: K1 + 2935/3271), probe p1433, states G, S, T.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1437/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1437
mkdir -p $B $O
echo "start $(date +%T) $(git -C $ROOT rev-parse HEAD)" > $O/run1437.log
for K in K1 K2; do
  rm -rf $B/$K && mkdir -p $B/$K && cp -r $ROOT/modules $B/$K/modules
  python3 -B $ROOT/audits/data/section-1437/runs/patch1437.py $B/$K/modules $K >> $O/run1437.log 2>&1 || { echo "PATCH FAIL $K" >> $O/run1437.log; exit 1; }
  diff -r $ROOT/modules $B/$K/modules > $O/patch_$K.diff
  g++ -O2 -std=c++20 $(root-config --cflags) -I$B/$K $ROOT/audits/data/section-1433/p1433.cpp -o $B/p_$K $(root-config --libs) \
    2> $O/build_$K.err || { echo "BUILD FAIL $K" >> $O/run1437.log; exit 1; }
done
echo "build $(date +%T)" >> $O/run1437.log
run() { ( ulimit -v 4000000; nice -n 5 env $3 $B/p_$2 muon,antimuon > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1437.log; }
run G_mumu K1 X1437=1
run S_mumu K1 CREM1437_CUT_M=4.83633e-17
run T_mumu K2 CREM1437_CUT_M=4.83633e-17
echo ALLDONE >> $O/run1437.log
