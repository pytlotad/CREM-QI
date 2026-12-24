#!/bin/bash
# audit 1294: validation of the new tree (copy made by reg.sh); the first output line (attribution) is dropped.
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1294
( cd $R/new && make -j3 crem_interactions_validation >/dev/null 2>&1 )
( cd $R/new && ./crem_interactions_validation 2>&1 | tail -n +2 > ../validation.txt; echo "EXIT ${PIPESTATUS[0]}" >> ../validation.txt )
echo DONE
