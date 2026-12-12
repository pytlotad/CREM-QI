#!/bin/bash
# audit 1027: probe p1027 on the tree before (821919c2) and after, and after with CREM_H_LAMB6_J_AVG=1
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1027; Q=/home/teddy/Projekty/CREM-QI
rm -rf $R/old; mkdir -p $R/old; ( cd $Q && git archive 821919c2 | tar -x -C $R/old )
O=$Q/audits/data/section-1027/out
g++ -O2 -std=c++20 $(root-config --cflags) -I$R/old -o $R/p_old $Q/audits/data/section-1027/p1027.cpp $(root-config --libs) && $R/p_old > $O/p1027_before.txt
g++ -O2 -std=c++20 $(root-config --cflags) -I$Q -o $R/p_new $Q/audits/data/section-1027/p1027.cpp $(root-config --libs) && $R/p_new > $O/p1027_after.txt
CREM_H_LAMB6_J_AVG=1 $R/p_new > $O/p1027_avg.txt
echo DONE
