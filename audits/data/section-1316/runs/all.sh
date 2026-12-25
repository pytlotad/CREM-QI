#!/bin/bash
# Audit 1316: static probe p1316 (engine headers of HEAD, engine untouched): s = 1, 2, 4, 8, 16, 32 x spin configurations 0..21,
# N = 801 points per state set; N = 1601 at s = 1 and 32 (quadrature check).
set -u; export LC_ALL=C; ulimit -v 2500000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1316; D=$R/audits/data/section-1316; O=$D/out
rm -rf $S; mkdir -p $S $O
cd $R
g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules $D/p1316.cpp -o $S/p1316 $(root-config --libs) 2>/dev/null || { echo "BLAD kompilacja"; exit 1; }
echo "build $(date +%T)"
: > $O/ham1316.txt; : > $O/ham1316_N2.txt
for s in 1 2 4 8 16 32; do for c in $(seq 0 21); do nice -n 5 $S/p1316 $s $c 801 >> $O/ham1316.txt || echo "FAIL $s $c"; done; done
for s in 1 32; do for c in $(seq 0 21); do nice -n 5 $S/p1316 $s $c 1601 >> $O/ham1316_N2.txt || echo "FAIL N2 $s $c"; done; done
echo "ALLDONE $(date +%T)"
