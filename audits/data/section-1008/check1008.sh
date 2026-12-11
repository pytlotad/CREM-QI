#!/bin/bash
# Audit 1008: production 2 / 5Ps without the switch vs 861 new (byte for byte); 5Ps with CREM_CAPTURE_EBK=1 vs without (same events).
set -u; export LC_ALL=C; A=/home/teddy/Projekty/CREM-QI/audits/data; D=$A/section-1008; X=$D/out/base; rm -rf $X; mkdir -p $X/861
S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s1008
tar -xJf $A/section-861/runs/runs861.tar.xz -C $X/861
p=TAK; for z in 2 5Ps; do same=TAK; for x in out.txt err.txt rc.txt; do cmp -s $S/reg/$z/$x $X/861/reg/new/$z/$x || same=NIE; done; [ $same = TAK ] || p=NIE; echo "produkcja zestaw $z = 861 new: $same"; done
echo "H1008p: $p"
g() { grep -o "sigma_capture = [0-9.e+-]* +/- [0-9.e+-]*" $1 | head -1; }
a=$(g $S/reg/5Ps/out.txt); b=$(g $S/reg/5Ps_ebk/out.txt); echo "579: $a"; echo "EBK: $b"
va=$(echo $a | awk '{print $3}'); vb=$(echo $b | awk '{print $3}')
ratio=$(awk -v a=$va -v b=$vb 'BEGIN{printf "%.4f", b/a}'); echo "ratio EBK/579 = $ratio"
awk -v r=$ratio 'BEGIN{print "H1008r (GLOWNA): " ((r>=1.05 && r<=1.25)?"TAK":"NIE")}'
grep "Capture observables\|para:ortho" $S/reg/5Ps/out.txt | head -2; grep "Capture observables" $S/reg/5Ps_ebk/out.txt | head -1
grep "CAPTURE_EBK1008" $S/reg/5Ps_ebk/err.txt; echo "rc: $(cat $S/reg/5Ps_ebk/rc.txt)"
rm -rf $X
