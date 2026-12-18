# Audit 1115: rules H1115h, g, n (prereg1115.txt).  A14=<unpacked runs of 1114> A11=<unpacked runs of 1111> python3 -B ana1115.py [DRY=1: shapes and checks only, no numbers]
# D (1097 / 1112 reading) = a + b + c + d:  a = HA EJs,  b = HA mu / (2 J^2) with J = J_tot + Lcm p,  c = HA (mu/8) m1 Phi1 / 2 pi,  d = -HA cm (c.m. correction, cycles 2-21).
# Noise = std of cycle-to-cycle differences; growth = var(diff, 650 - 1000 tys.) - var(diff, 50 - 300 tys.); share of a component = its growth / growth of D.
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); A14 = os.environ['A14']; A11 = os.environ['A11']; DRY = os.environ.get('DRY') == '1'
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
H = {}; pr = lambda t: print(t, flush=True); WE, WM, WL = (5e4, 3e5), (3e5, 6.5e5), (6.5e5, 1e6); NM = 'abcd'
def comp(path, L0):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / 8; dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    X = dict(a=HA * c['EJs'], b=HA * mu / (2 * J * J), c=HA * k * c['m1'] * c['Phi1'] / (2 * math.pi), d=-HA * cm); r = rd(path, L0, 1)
    return c['t'], X, r['D']
R = {}; ok = True
for lab, path, L0 in (('P_F0', os.path.join(A14, 'P_F0.txt'), 2.), ('P_F1', os.path.join(A14, 'P_F1.txt'), 2.), ('N_F0', os.path.join(A11, 'N_F0.txt'), 1.), ('N_F1', os.path.join(A11, 'N_F1.txt'), 1.)):
    t, X, Dv = comp(path, L0); S = X['a'] + X['b'] + X['c'] + X['d']; err = float(np.max(np.abs(S - Dv))); ok &= err <= 1e-6
    sd = lambda y, w: float(np.std(np.diff(y)[((t >= w[0]) & (t < w[1]))[1:]]))
    G = sd(Dv, WL) ** 2 - sd(Dv, WE) ** 2; sh = {n: (sd(X[n], WL) ** 2 - sd(X[n], WE) ** 2) / G for n in NM}; rt = {n: (sd(X[n], WL) / sd(X[n], WE) if sd(X[n], WE) > 0 else (math.inf if sd(X[n], WL) > 0 else 1.0)) for n in NM}
    R[lab] = (sh, rt)
    if DRY: pr(f"{lab}: cykli {len(t)}, a+b+c+d = D: {'tak' if err <= 1e-6 else 'NIE'}, okna niepuste: {all(((t >= w[0]) & (t < w[1])).sum() > 100 for w in (WE, WM, WL))}"); continue
    pr(f"{lab}: |a+b+c+d - D| max {err:.1e} MHz; szum D (std roznic) {sd(Dv, WE):.4f} / {sd(Dv, WM):.4f} / {sd(Dv, WL):.4f} MHz; wzrost wariancji {G:+.2e}")
    for n in NM: pr(f"   {n}: std roznic {sd(X[n], WE):.4f} / {sd(X[n], WM):.4f} / {sd(X[n], WL):.4f} MHz; wzrost x{rt[n]:.2f}; udzial we wzroscie {sh[n]:+.2f}")
    u = ((t >= WL[0]) & (t < WL[1]))[1:]; cc = np.corrcoef([np.diff(X[n])[u] for n in NM]); pr("   korelacje roznic (650 - 1000 tys.) ab ac ad bc bd cd: " + ' '.join(f"{cc[i, j]:+.2f}" for i in range(4) for j in range(i + 1, 4)))
dom = lambda lab: max(NM, key=lambda n: R[lab][0][n]); win = lambda lab: R[lab][0][dom(lab)] >= .8 and R[lab][1][dom(lab)] >= 2
H['h'] = ok; H['g'] = win('P_F0') and win('P_F1') and dom('P_F0') == dom('P_F1'); H['n'] = all(dom(l) == dom('P_F0') for l in ('N_F0', 'N_F1'))
if not DRY: pr(f"skladnik dominujacy: P_F0 {dom('P_F0')}, P_F1 {dom('P_F1')}, N_F0 {dom('N_F0')}, N_F1 {dom('N_F1')}")
for q in 'hgn': pr(f"H1115{q}: {'TAK' if H[q] else 'NIE'}" if not DRY else f"H1115{q}: (ukryte)")
