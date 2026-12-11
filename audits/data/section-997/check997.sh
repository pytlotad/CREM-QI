#!/bin/bash
# Audit 997: byte-for-byte comparison of the 6 controls with the archives (996, 836, 994) and of production sets 2 / 5Ps with 861.
set -u; export LC_ALL=C; A=/home/teddy/Projekty/CREM-QI/audits/data; D=$A/section-997; X=$D/out/base; rm -rf $X; mkdir -p $X
S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s997
for s in 996 836 994 861; do mkdir -p $X/$s; tar -xJf $A/section-$s/runs/runs$s.tar.xz -C $X/$s; done
n=0; t=0
for pr in "N_O_ops 996/runs/OX/D_F1_ops_u5e_s2048 1 0" "N_O_pps 996/runs/OX/D_F0_pps_u5e_s2048 1 0" "N_O_H0 996/runs/OX/D_F0_H_u5e_s2048 1 0" "N_O_H1 996/runs/OX/D_F1_H_u5e_s2048 1 0" \
          "G_O 836/runs/OS/D_F1_ops_u5e_s2048 0 0" "N_Z_H0 994/runs/ZX/D_F0_H_u5e_s2048 0 1"; do set -- $pr
  if cmp -s $D/out/runs/$1.err $X/$2.err; then v=TAK; n=$((n+1)); else v=NIE; fi
  a=$(grep -c "PAIR ORETEXACT996 on" $D/out/runs/$1.err); b=$(grep -c "PAIR TULEXACT994 on" $D/out/runs/$1.err)
  [ "$a" = "$3" ] && [ "$b" = "$4" ] && t=$((t+1))
  printf "%-8s = %-36s %s  (ORETEXACT996 %d / %d, TULEXACT994 %d / %d)\n" $1 $2 $v $a $3 $b $4
done
echo "H997k (GLOWNA): $n/6 bajt w bajt -> $([ $n = 6 ] && echo TAK || echo NIE)"
echo "H997r: $t/6 zgodne co do wierszy -> $([ $t = 6 ] && echo TAK || echo NIE)"
p=TAK; for z in 2 5Ps; do same=TAK; for x in out.txt err.txt rc.txt; do cmp -s $S/reg/$z/$x $X/861/reg/new/$z/$x || same=NIE; done; [ $same = TAK ] || p=NIE; echo "produkcja zestaw $z = 861 new: $same"; done
echo "H997p: $p"
rm -rf $X
