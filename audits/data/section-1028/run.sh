#!/bin/bash
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1028; Q=/home/teddy/Projekty/CREM-QI; mkdir -p $R
g++ -O2 -std=c++20 $(root-config --cflags) -I$Q -o $R/p $Q/audits/data/section-1028/p1028.cpp $(root-config --libs)
mkdir -p $Q/audits/data/section-1028/out
$R/p > $Q/audits/data/section-1028/out/p1028.txt
CREM_NO_H_LAMB=1 $R/p > $Q/audits/data/section-1028/out/p1028_nolamb.txt
echo DONE
# part of the anomalous moment: lambda = 1 (g = 2) with and without the Lamb import
CREM_SOMMERFELD_DIRAC_G=1 CREM_NO_H_LAMB=1 $R/p > $Q/audits/data/section-1028/out/p1028_g2_nolamb.txt
echo DONE2
