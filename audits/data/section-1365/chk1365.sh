#!/bin/bash
# Audit 1365: file control local1325 vs local1365 (rules F1-F3 of prereg1365.txt).  One process at a time, nice 5, ulimit -v 2500000.
set -u; export LC_ALL=C
D=$(cd "$(dirname "$0")" && pwd); S=/tmp/claude-1000/s/069245006898/scratchpad/s1365; mkdir -p $S; O=$D/out/chk1365.txt; : > $O
g++ -O3 -march=native -std=c++17 -o $S/a1325 $D/../section-1325/local1325.cpp && g++ -O3 -march=native -std=c++17 -o $S/a1365 $D/local1365.cpp || { echo BLAD kompilacja >> $O; exit 1; }
J=$(python3 -B $D/../section-1357/runs/jobs1357.py); line() { echo "$J" | grep "^$1 " | cut -d' ' -f2- | sed 's/TEND=[0-9]*/TEND=300/'; }
run() { ( ulimit -v 2500000; nice -n 5 env $2 $S/$1 > $S/$1.out 2> $S/$1.err; echo $? > $S/$1.rc ); }
f1=1
for k in E_H_F0 E_H_F1 E_Ps_o E_Ps_p D3OK; do
  if [ $k = D3OK ]; then a="$(line E_Ps_o) D3=1 SOF=1 TILT=30 SOQ=0 SSD=0"; else a="$(line $k)"; fi
  run a1325 "$a"; run a1365 "$a"
  so=$(cmp -s $S/a1325.out $S/a1365.out && echo TAK || echo NIE); se=$(cmp -s $S/a1325.err $S/a1365.err && echo TAK || echo NIE); r1=$(cat $S/a1325.rc); r2=$(cat $S/a1365.rc)
  echo "F1 $k: stdout $so ($(wc -l < $S/a1365.out) linii), stderr $se, kod 1325 $r1 / 1365 $r2" >> $O
  [ $so = TAK ] && [ $se = TAK ] && [ $r1 = $r2 ] || f1=0
done
f2=1
for k in SPHI SOQ SPS DIRK; do
  case $k in SPHI) a="$(line E_H_F0) D3=1";; SOQ) a="$(line E_Ps_o) D3=1 SSD=0";; SPS) a="$(line E_Ps_o) D3=1 SSD=0 SOQ=0 SPS=1";; DIRK) a="$(line E_Ps_o) D3=1 SSD=0 SOQ=0 DIRK=1 DARW=1 DSEL=1";; esac
  run a1325 "$a"; run a1365 "$a"; r1=$(cat $S/a1325.rc); r2=$(cat $S/a1365.rc); m=$(grep -c '1362' $S/a1365.err)
  echo "F2 D3 1 + $k: local1365 kod $r2, komunikat 1365 $m; RAPORT local1325 kod $r1 ($(head -c 80 $S/a1325.err | tr '\n' ' '))" >> $O
  [ $r2 = 4 ] && [ $m = 1 ] || f2=0
done
dl=$(diff $D/../section-1325/local1325.cpp $D/local1365.cpp | grep -c '^<'); da=$(diff $D/../section-1325/local1325.cpp $D/local1365.cpp | grep -c '^>')
echo "F3: linie usuniete $dl, dodane $da (oczekiwane 0 / 3)" >> $O
echo "F1 (GLOWNA): $([ $f1 = 1 ] && echo TAK || echo NIE)" >> $O; echo "F2: $([ $f2 = 1 ] && echo TAK || echo NIE)" >> $O
echo "F3: $([ $dl = 0 ] && [ $da = 3 ] && echo TAK || echo NIE)" >> $O
