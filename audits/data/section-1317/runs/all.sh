#!/bin/bash
# Audit 1317: static probe p1317 (engine headers of HEAD, engine untouched): s = 1, 2, 4, 8, 16, 32 x spin configurations 0..21,
# N = 401 points, NH = 512 history samples; NH = 1024 at s = 1 and 32 (history check).
set -u; export LC_ALL=C; ulimit -v 2500000
R=/home/teddy/Projekty/CREM-QI; S=/tmp/claude-1000/s/069245006898/scratchpad/s1317; D=$R/audits/data/section-1317; O=$D/out
rm -rf $S; mkdir -p $S $O
cd $R
g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules $D/p1317.cpp -o $S/p1317 $(root-config --libs) 2>/dev/null || { echo "BLAD kompilacja"; exit 1; }
echo "build $(date +%T)"
: > $O/ret1317.txt; : > $O/ret1317_NH2.txt
for s in 1 2 4 8 16 32; do for c in $(seq 0 21); do nice -n 5 $S/p1317 $s $c 401 512 >> $O/ret1317.txt || echo "FAIL $s $c"; done; echo "s $s $(date +%T)"; done
for s in 1 32; do for c in $(seq 0 21); do nice -n 5 $S/p1317 $s $c 401 1024 >> $O/ret1317_NH2.txt || echo "FAIL NH2 $s $c"; done; done
echo "ALLDONE $(date +%T)"
