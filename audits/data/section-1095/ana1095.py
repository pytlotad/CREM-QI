# Audit 1095: rules H1095h, e, f, p, q (prereg1095.txt).  env REF = extracted runs1094 (AEPSI 0).  python3 ana1095.py [pred] (pred: prediction only).
import os, sys, math, numpy as np
D95 = os.path.dirname(os.path.abspath(__file__)); P94 = os.path.join(D95, '..', 'section-1094', 'ana1094.py')
src = open(P94).read(); src = src[:src.index("RR = {(a, ch, k)")]; __file__ = P94; exec(src); HAG = 10969.045
a_e = G2_ = 2.00231930436 / 2 - 1; mu = 1836.15267343 / 1837.15267343
PE = lambda L, s, f: MHZ(s * a_e * mu / (8 * 137.0 ** 2 * L * (L if f == 1 else L - s)))     # MHz, level shift of the anomalous phase
E = {(a, f): PE(L, s, f) for a, L, s in (('A', 1., -.5), ('D', 2., .5)) for f in (1, 2)}; dir0 = MHZ(PRED)
pr('=== PROGNOZA ===')
for f in (1, 2): pr(f"  AEPSI {f}: 2P1/2 {E[('A', f)]:+.3f}, 2P3/2 {E[('D', f)]:+.3f} -> rozszczepienie {E[('D', f)] - E[('A', f)]:+.3f} MHz ({(E[('D', f)] - E[('A', f)]) / dir0 / a_e:.4f} a_e x Dirac; Dirac-Pauli: 2) | Dirac + a_e {dir0 + E[('D', f)] - E[('A', f)]:.3f} MHz | z przesunieciem pol XROT 1 k 0,5 (1094, +1,814): {dir0 + 1.814 + E[('D', f)] - E[('A', f)]:.3f}")
if len(sys.argv) > 1: sys.exit()
REF = os.environ['REF']; R95 = os.path.join(D95, 'out', 'runs'); H = {}; RR = {}
for ch in ('F0', 'F1'):
    for a, L in (('A', 2), ('D', 4)):
        for f in (0, 1, 2): R_ = REF if f == 0 else R95; RR[(a, ch, f)] = one(('' if f == 0 else f'{f}_') + f'{a}_P_F_H_{ch}_n2_L{L}_q10_k05', L / 2)
H['h'] = all(r['ok'] for r in RR.values()); H['e'] = H['f'] = H['h']
pr('=== H1095e (GLOWNA E): zmiana energii EJs wobec AEPSI 0 w tym samym stanie [MHz] (bieg / prognoza); H1095f: L, D ===')
for (a, ch, f), r in sorted(RR.items()):
    if not f: continue
    o = RR[(a, ch, 0)]; de, dd, dl, dj = MHZ(r['Ek'] - o['Ek']), MHZ(r['D'] - o['D']), r['Lk'] - o['Lk'], r['Jt'] - o['Jt']; g = abs(de - E[(a, f)]) <= .6; gf = abs(dd) <= .6 and abs(dl) <= 1e-6; H['e'] &= g; H['f'] &= gf
    pr(f"  {'2P1/2' if a == 'A' else '2P3/2'} {ch} AEPSI {f}: dE {de:+.3f} / {E[(a, f)]:+.3f} {'T' if g else 'N'} | dJ {dj:+.3e} ({MHZ(dj * mu / 8):+.3f} MHz) | dD {dd:+.3f} MHz, dL {dl:+.1e} {'T' if gf else 'N'} | {'ust.' if r['ok'] else 'NIEUSTALONY'}")
pr('=== rozszczepienie 2P3/2 - 2P1/2, k 0,5, XROT 1 (AEPSI 0 z reguly 1068 + zmiana energii EJs z biegow) ==='); V = {}
for f in (0, 1, 2):
    v = []
    for ch in ('F0', 'F1'):
        x, y, x0, y0 = RR[('D', ch, f)], RR[('A', ch, f)], RR[('D', ch, 0)], RR[('A', ch, 0)]; e = MHZ(x0['Er'] - y0['Er'] + (x['Ek'] - x0['Ek']) - (y['Ek'] - y0['Ek'])); v.append(e); pr(f"  AEPSI {f} {ch}: {e:.3f} MHz = {CM(e):.5f} cm = {MZ2E(e):.5f} ueV | przez regule 1068 + wzor fazy {MHZ(x['Er'] - y['Er']) + (E[('D', f)] - E[('A', f)] if f else 0):.3f}")
    V[f] = np.mean(v); pr(f"  AEPSI {f} srednia F: {V[f]:.3f} MHz = {CM(V[f]):.5f} cm = {MZ2E(V[f]):.5f} ueV | wobec pomiaru 10 969,045(15) MHz (Hagley, Pipkin 1994): {V[f] - HAG:+.3f} MHz ({V[f] / HAG - 1:+.2e})")
H['p'] = H['h'] and abs(V[2] - HAG) <= 3; H['q'] = H['h'] and abs(V[1] - HAG) > 5
pr('=== WERDYKTY ===')
for k in 'hefpq': pr(f"H1095{k}: {'TAK' if H[k] else 'NIE'}")
