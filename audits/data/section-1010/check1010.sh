#!/bin/bash
# Audit 1010: production 2 = 861 new; 5Ps default = 1008 5Ps_ebk; 5Ps legacy = 861 new 5Ps (out, err, rc byte for byte).
set -u; export LC_ALL=C; A=/home/teddy/Projekty/CREM-QI/audits/data; D=$A/section-1010; X=$D/out/base; rm -rf $X; mkdir -p $X/861 $X/1008
S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s1010
tar -xJf $A/section-861/runs/runs861.tar.xz -C $X/861; tar -xJf $A/section-1008/runs/runs1008.tar.xz -C $X/1008
cmp3() { s=TAK; for x in out.txt err.txt rc.txt; do cmp -s $1/$x $2/$x || s=NIE; done; echo $s; }
a=$(cmp3 $S/reg/2 $X/861/reg/new/2); b=$(cmp3 $S/reg/5Ps $X/1008/reg/5Ps_ebk); c=$(cmp3 $S/reg/5Ps_legacy $X/861/reg/new/5Ps)
echo "H1010a: produkcja 2 = 861 new: $a"; echo "H1010b (GLOWNA): 5Ps domyslny = 1008 5Ps_ebk: $b"; echo "H1010c: 5Ps legacy = 861 new 5Ps: $c"
grep -h "CAPTURE_EBK1008" $S/reg/5Ps/err.txt $S/reg/5Ps_legacy/err.txt; grep -o "sigma_capture = [0-9.e+-]* +/- [0-9.e+-]*" $S/reg/5Ps/out.txt $S/reg/5Ps_legacy/out.txt
rm -rf $X
