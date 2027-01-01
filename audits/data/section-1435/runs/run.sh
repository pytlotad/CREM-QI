#!/bin/bash
# Audit 1435: copy HEAD modules/ to scratch, patch ONE line (LW field cutoff from CREM1435_CUT_M), run probe p1433 per state.
export LC_ALL=C
ROOT=/home/teddy/Projekty/CREM-QI
O=$ROOT/audits/data/section-1435/out
B=/tmp/claude-1000/s/069245006898/scratchpad/r1435
mkdir -p $B $O
echo "start $(date +%T) $(git -C $ROOT rev-parse HEAD)" > $O/run1435.log
rm -rf $B/modules && cp -r $ROOT/modules $B/modules
OLD='    const double fieldDistance=std::max(distance,nuclearCutoff);'
NEW='    static const double cut1435=[]{ const char* t=std::getenv("CREM1435_CUT_M"); return t?std::atof(t):nuclearCutoff; }(); const double fieldDistance=std::max(distance,cut1435);'
python3 -B - "$B/modules/retarded_charge_kinematics.hpp" "$OLD" "$NEW" <<'PY'
import sys
p, old, new = sys.argv[1:4]; s = open(p).read(); assert s.count(old) == 1; open(p, 'w').write(s.replace(old, new))
PY
[ $? -eq 0 ] || { echo "PATCH FAIL" >> $O/run1435.log; exit 1; }
diff $ROOT/modules/retarded_charge_kinematics.hpp $B/modules/retarded_charge_kinematics.hpp > $O/patch1435.diff
g++ -O2 -std=c++20 $(root-config --cflags) -I$B $ROOT/audits/data/section-1433/p1433.cpp -o $B/p1435 $(root-config --libs) \
  2> $O/build1435.err || { echo "BUILD FAIL" >> $O/run1435.log; exit 1; }
echo "build $(date +%T)" >> $O/run1435.log
run() { ( ulimit -v 4000000; nice -n 5 env $2 $B/p1435 $3 > $O/$1.txt 2> $O/$1.err ); echo "done $1 rc $? $(date +%T)" >> $O/run1435.log; }
run G_mumu "X1435=1" muon,antimuon
run S_mumu "CREM1435_CUT_M=4.83633e-17" muon,antimuon
run Z_mumu "CREM1435_CUT_M=0" muon,antimuon
run Rp_pp "CREM1435_CUT_M=5.44617e-18" proton,antiproton
run Rt_tt "CREM1435_CUT_M=2.87616e-18" tau,antitau
run P0_Ps "CREM1435_CUT_M=0" electron,positron
echo ALLDONE >> $O/run1435.log
