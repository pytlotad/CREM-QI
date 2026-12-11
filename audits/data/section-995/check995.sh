#!/bin/bash
# Audit 995: byte-for-byte comparison of the 7 controls with the archives (994, 835, 836) and of production sets 2 / 5Ps with 861.
set -u; export LC_ALL=C; A=/home/teddy/Projekty/CREM-QI/audits/data; D=$A/section-995; X=$D/out/base; rm -rf $X; mkdir -p $X
S=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s995
for s in 994 835 836 861; do mkdir -p $X/$s; tar -xJf $A/section-$s/runs/runs$s.tar.xz -C $X/$s; done
n=0; t=0
for pr in "N_Z_ops 994/runs/ZX/D_F1_ops_u5e_s2048 1" "N_Z_pps 994/runs/ZX/D_F0_pps_u5e_s2048 1" "N_Z_H0 994/runs/ZX/D_F0_H_u5e_s2048 1" "N_Z_H1 994/runs/ZX/D_F1_H_u5e_s2048 1" \
          "G_Z 835/runs/ZS/D_F0_H_u5e_s2048 0" "E_ZT 835/runs/ZS/D_F0_H_u5e_s2048 0" "N_O 836/runs/OS/D_F1_ops_u5e_s2048 0"; do set -- $pr
  if cmp -s $D/out/runs/$1.err $X/$2.err; then v=TAK; n=$((n+1)); else v=NIE; fi
  k=$(grep -c "PAIR TULEXACT994 on" $D/out/runs/$1.err); [ "$k" = "$3" ] && t=$((t+1))
  printf "%-8s = %-36s %s  (TULEXACT994 %d, oczekiwane %d)\n" $1 $2 $v $k $3
done
echo "H995k (GLOWNA): $n/7 bajt w bajt -> $([ $n = 7 ] && echo TAK || echo NIE)"
echo "H995r: $t/7 zgodne co do wiersza TULEXACT994 -> $([ $t = 7 ] && echo TAK || echo NIE)"
p=TAK; for z in 2 5Ps; do same=TAK; for x in out.txt err.txt rc.txt; do cmp -s $S/reg/$z/$x $X/861/reg/new/$z/$x || same=NIE; done; [ $same = TAK ] || p=NIE; echo "produkcja zestaw $z = 861 new: $same"; done
echo "H995p: $p"
rm -rf $X
