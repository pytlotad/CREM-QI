#!/bin/bash
# audit 1030: probe p1030 on the tree before (258ccea3) and after, and after with CREM_H_ANOM_EXACT=1
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1030; Q=/home/teddy/Projekty/CREM-QI
rm -rf $R/old; mkdir -p $R/old; ( cd $Q && git archive 258ccea3 | tar -x -C $R/old --exclude=audits --exclude=distributions )
O=$Q/audits/data/section-1030/out
g++ -O2 -std=c++20 $(root-config --cflags) -I$R/old -o $R/p_old $Q/audits/data/section-1030/p1030.cpp $(root-config --libs) && $R/p_old > $O/p1030_before.txt
g++ -O2 -std=c++20 $(root-config --cflags) -I$Q -o $R/p_new $Q/audits/data/section-1030/p1030.cpp $(root-config --libs) && $R/p_new > $O/p1030_after.txt
CREM_H_ANOM_EXACT=1 $R/p_new > $O/p1030_exact.txt
echo DONE
