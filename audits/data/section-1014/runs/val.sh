#!/bin/bash
# audit 1014: validation after updating the positronium [W] rows (copy of the tree in the scratchpad)
ulimit -v 4000000; export LC_ALL=C
R=/tmp/claude-1000/s/069245006898/scratchpad/r1014
cp /home/teddy/Projekty/CREM-QI/modules/maxwell_validation.hpp $R/new/modules/
( cd $R/new && make -j4 crem_interactions_validation >/dev/null 2>&1 )
( cd $R/new && ./crem_interactions_validation > ../validation_after.txt 2>&1; echo EXIT $? >> ../validation_after.txt )
echo DONE
