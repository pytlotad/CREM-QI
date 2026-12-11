#!/usr/bin/env python3
# Audit 1003 POST HOC: same code as p1003.py, larger radial cut-off r_max = max(200/dk, RF*(L+2)/k_f) and more partial waves (LF).
import sys, math, numpy as np
RF = float(sys.argv[1]); LF = float(sys.argv[2]); pts = [(float(a), float(b)) for a, b in (p.split(',') for p in sys.argv[3:])]
src = open('p1003.py').read().split('F0_1001 =')[0]
src = src.replace("Rmax = 200.0 / dk; X = math.sqrt(Rmax)",
                  "L = int(LF * 4 * ki * ki / Eph + 60); Rmax = max(200.0 / dk, RF * (L + 2) / kf); X = math.sqrt(Rmax)")
src = src.replace("    om = Eph; v = ki\n    L = int(4 * ki * v / om + 60)\n", "")
exec(src)
for ei, fr in pts:
    ge = g_exact(ei, ei * fr).real
    gn, L, N, cn = gaunt(ei, fr, 'numerov'); gw, _, _, cw = gaunt(ei, fr, 'ebk')
    print(f"RF {RF} LF {LF} eps_i {ei:.0e} E/K {fr}: g_exact {ge:.5f} Num {gn:.5f} ({gn/ge:.4f}) EBK {gw:.5f} ({gw/ge:.4f}) L {L} N {N} conv {cn and cw}", flush=True)
