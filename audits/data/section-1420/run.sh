#!/bin/bash
# Audit 1420: build and run the probe (offline, modules unchanged).
set -e
export LC_ALL=C
R=/home/teddy/Projekty/CREM-QI; O=$R/audits/data/section-1420/out; S=/tmp/claude-1000/s/069245006898/scratchpad/s1420
mkdir -p $S $O
cd $R && g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules audits/data/section-1420/p1420.cpp -o $S/p1420 $(root-config --libs)
(ulimit -v 2500000; nice -n 5 $S/p1420 > $O/p1420.txt 2> $O/p1420.err)
