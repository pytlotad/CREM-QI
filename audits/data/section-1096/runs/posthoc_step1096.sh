#!/bin/bash
# Audit 1096 POST HOC: free 2P orbits (KAPPA = KAPR = 0) at H 0.005 / 0.0025 / 0.00125, TEND 3000: growth of Py = p1 + p2 per unit time.  $1 = compiled local1096, $2 = output dir
set -eu; export LC_ALL=C; D=$(cd "$(dirname "$0")" && pwd); mkdir -p "$2"
python3 -B $D/jobs1096.py | grep '^G5_._P_F_H_F0.*k05' | while read n r; do for h in 0.005 0.0025 0.00125; do
  env $(echo $r | sed -E 's/KAPPA=\S+/KAPPA=0/;s/KAPR=\S+/KAPR=0/;s/TEND=\S+/TEND=3000/') H=$h "$1" > "$2/${n}_h$h.txt"; done; done
