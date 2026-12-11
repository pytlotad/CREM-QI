#!/usr/bin/env python3
# Audit 1004: blind confirmation of 1003 on a new grid; emission mapping of the reference g_vH((K - E)/Ry, E/Ry);
# r_max = max(200/dk, 5 (L + 2)/k_f).  Waves and sums as in ../section-1003/p1003.py.  Engine untouched.
import math, time
src = open('../section-1003/p1003.py').read().split('F0_1001 =')[0]
src = src.replace("src = open('../section-1000/p1000.py')", "src = open('../section-1000/p1000.py')")
src = src.replace("Rmax = 200.0 / dk; X = math.sqrt(Rmax)",
                  "L = int(4 * ki * ki / Eph + 60); Rmax = max(200.0 / dk, 5.0 * (L + 2) / kf); X = math.sqrt(Rmax)")
src = src.replace("    om = Eph; v = ki\n    L = int(4 * ki * v / om + 60)\n", "")
assert "5.0 * (L + 2) / kf" in src
exec(src)
Ry_eV = 13.605693122994; hc = 1239.84198
t0 = time.time(); q = 0; w_ok = 0
print(" eps_i   E/K    E [eV]      E [MHz]      lambda [nm]  g_exact   g_Numerov  g_EBK     g_1000    Num/ex   EBK/ex   1000/ex  L    N")
for ei in (1e-1, 10.0, 1e3):
    for fr in (0.3, 0.7, 0.99):
        ge = g_exact(ei * (1 - fr), ei * fr).real
        gn, L, N, cn = gaunt(ei, fr, 'numerov'); gw, _, _, cw = gaunt(ei, fr, 'ebk')
        gm = g_model(ei, ei * fr)
        EeV = ei * fr * Ry_eV
        print(f" {ei:6.0e}  {fr:4.2f}  {EeV:10.4e}  {EeV/4.135667696e-15/1e6:11.5e}  {hc/EeV:11.5e}  {ge:8.5f}  {gn:8.5f}  {gw:8.5f}  {gm:8.5f}"
              f"  {gn/ge:7.4f}  {gw/ge:7.4f}  {gm/ge:7.4f}  {L:3d}  {N:6d}  conv {cn and cw}  [{time.time()-t0:.0f} s]", flush=True)
        q += abs(gn / ge - 1) <= 5e-3; w_ok += abs(gw / ge - 1) <= 0.10
print(f"H1004q: {q}/9 -> {'TAK' if q == 9 else 'NIE'}")
print(f"H1004w (GLOWNA): {w_ok}/9 -> {'TAK' if w_ok == 9 else 'NIE'}")
