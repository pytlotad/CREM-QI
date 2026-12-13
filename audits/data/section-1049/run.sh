#!/bin/bash
ulimit -v 4000000; export LC_ALL=C
cd $(dirname $0)
date +%H:%M:%S > t_start
r(){ t=$1; shift; env CREM_EMISSION_LEDGER=1 PAIR=proton,electron "$@" ../p585 0 > $t.out 2> $t.err; date +%H:%M:%S > t_$t; }
r H3s NLEV=3 LFRAC=0.16666666666666666
r H3d NLEV=3 LFRAC=0.8333333333333334
r H4s NLEV=4 LFRAC=0.125
r H4d NLEV=4 LFRAC=0.625
echo DONE > done
