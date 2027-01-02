#!/bin/bash
# audit 1445: validation of HEAD (code commit) in two modes, run by the author, nothing else running.
# V1: default (point dipole for all pairs); V2: CREM_LEGACY_PS_MAGNETIC_LOOP=1 (Ps loop).
# The first output line (attribution) is dropped.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1445; O=/home/teddy/Projekty/CREM-QI/audits/data/section-1445/out
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1445; mkdir -p $R $O
( cd /home/teddy/Projekty/CREM-QI && git archive HEAD | tar -x -C $R --exclude=audits )
( cd $R && make -j3 crem_interactions_validation >/dev/null 2>&1 )
ls -l $R/crem_interactions_validation || exit 1
( cd $R && ./crem_interactions_validation 2>&1 | tail -n +2 > $O/validation1445_default.txt; echo "EXIT ${PIPESTATUS[0]}" >> $O/validation1445_default.txt )
( cd $R && CREM_LEGACY_PS_MAGNETIC_LOOP=1 ./crem_interactions_validation 2>&1 | tail -n +2 > $O/validation1445_loop.txt; echo "EXIT ${PIPESTATUS[0]}" >> $O/validation1445_loop.txt )
rm -rf /tmp/claude-1000/s/069245006898/scratchpad/r1445
echo DONE
