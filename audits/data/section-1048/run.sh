#!/bin/bash
ulimit -v 4000000; export LC_ALL=C
cd $(dirname $0)
date +%H:%M:%S > t_start
env CREM_EMISSION_LEDGER=1 PAIR=proton,electron NLEV=4 LFRAC=0.375 ../p585 0 > H4p.out 2> H4p.err; date +%H:%M:%S > t_4p
env CREM_EMISSION_LEDGER=1 PAIR=proton,electron NLEV=5 LFRAC=0.3 ../p585 0 > H5p.out 2> H5p.err; date +%H:%M:%S > t_5p
echo DONE > done
