#!/bin/bash
# Audit 876 POST HOC (after ana876 results): K_H1 (kappa 0, N0 1,25) at smaller kernel width -- seam hypothesis R_seam ~ (w / a)^2.
set -u; export LC_ALL=C; ulimit -v 4000000
D=$(cd "$(dirname "$0")/.." && pwd); B=/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/s876/local876; O=$D/out/runs
COM="MODE=1 WDELAY=1 LL=1 RCUT=0.1 C=137.035999084 E0=0 TEND=40000 DIP=1 DIPT0=20000 DIPP=10000 DIPW=8 N0=1.25 KAPPA=0"
( ulimit -v 2500000; env $COM W=0.125 $B > $O/PH_K_H1_w125.txt ) & ( ulimit -v 2500000; env $COM W=0.0625 DX=0.025 $B > $O/PH_K_H1_w0625.txt ) & wait
echo "PHDONE $(date +%T)"
