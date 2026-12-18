# Audit 1115 POST HOC (after the prereg rules): per window, correlation of cycle differences of a = HA EJs and b = HA mu / 2J^2, and the part of
# each not explained by the other (std * sqrt(1 - rho^2)); b part also in J units (/ (HA mu / J^3)).  Same env as ana1115.py.
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); A14 = os.environ['A14']; A11 = os.environ['A11']
p = os.path.join(D0, 'ana1115.py'); s = open(p).read(); exec(s[s.index('import os'):s.index('R = {}; ok = True')])
for lab, path, L0, n in (('P_F0', os.path.join(A14, 'P_F0.txt'), 2., 2), ('P_F1', os.path.join(A14, 'P_F1.txt'), 2., 2), ('N_F0', os.path.join(A11, 'N_F0.txt'), 1., 2), ('N_F1', os.path.join(A11, 'N_F1.txt'), 1., 2)):
    t, X, Dv = comp(path, L0); da, db = np.diff(X['a']), np.diff(X['b']); out = []
    for w in ((5e4, 1.75e5), (1.75e5, 3e5), WM, WL):
        u = ((t >= w[0]) & (t < w[1]))[1:]; r = np.corrcoef(da[u], db[u])[0, 1]; ea = da[u].std() * math.sqrt(1 - r * r); eb = db[u].std() * math.sqrt(1 - r * r)
        out.append(f"{w[0] / 1e3:.0f}-{w[1] / 1e3:.0f} tys.: rho {r:+.3f}, a| {ea:.3f}, b| {eb:.3f} MHz = {eb / (HA * mu / n ** 3) / math.sqrt(2):.1e} w J")
    print(lab + ': ' + ';  '.join(out))
