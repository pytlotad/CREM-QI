#!/bin/sh
# Audit 1043: run the rebuilt validation (tree a691849e + modules/maxwell_validation.hpp of 1043) and keep the output
# without its first (attribution) line.  Run from anywhere: sh /tmp/claude-1000/s/069245006898/scratchpad/v1043/run1043.sh
cd /tmp/claude-1000/s/069245006898/scratchpad/v1043 || exit 1
ulimit -v 4000000
export LC_ALL=C
date +%H:%M:%S > start.txt
./crem_interactions_validation > raw.txt 2>&1
echo "EXIT $?" >> raw.txt
tail -n +2 raw.txt > validation.txt
rm -f raw.txt
date +%H:%M:%S > done.txt
grep -n "g_J\|validation verdict" validation.txt
