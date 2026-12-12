#!/bin/bash
# audit 1029: probe p1029 on the tree before (c3ae4dd4) and after, and after with CREM_H_ANOM_X1=1
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1029; Q=/home/teddy/Projekty/CREM-QI
rm -rf $R/old; mkdir -p $R/old; ( cd $Q && git archive c3ae4dd4 | tar -x -C $R/old --exclude=audits --exclude=distributions )
O=$Q/audits/data/section-1029/out
g++ -O2 -std=c++20 $(root-config --cflags) -I$R/old -o $R/p_old $Q/audits/data/section-1029/p1029.cpp $(root-config --libs) && $R/p_old > $O/p1029_before.txt
g++ -O2 -std=c++20 $(root-config --cflags) -I$Q -o $R/p_new $Q/audits/data/section-1029/p1029.cpp $(root-config --libs) && $R/p_new > $O/p1029_after.txt
CREM_H_ANOM_X1=1 $R/p_new > $O/p1029_x1.txt
echo DONE
