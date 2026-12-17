# Audit 1109: rules H1109h, j, z, s, b, f (prereg1109.txt).  python3 -B ana1109.py [env RUNS].  x = L - Lcm - 1 (1108).
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); H = {}; pr = lambda s: print(s, flush=True)
def rd(p):
    ls = open(p).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    return {h: a[:, i] for i, h in enumerate(hd)}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls) and any('# 1107 BETA' in l for l in ls) == (os.path.basename(p)[0] == 'B')
R = {f'{a}_{c}': rd(os.path.join(RUNS, f'{a}_{c}.txt')) for a in 'ZYB' for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); E = {}
pr('x = L - Lcm - 1 (x 1e-6) w dziesieciu czesciach biegu; srednie z ostatniej 1/5 i z dwoch ostatnich 1/10')
for k, (c, ok) in R.items():
    x = c['L'] - c['Lcm'] - 1; m = len(x); q = [x[int(i * m / 10):int((i + 1) * m / 10)].mean() for i in range(10)]; w = slice(int(.8 * m), m); E[k] = (x[w].mean(), c['J_tot'][w].mean() - 2, q)
    pr(f"  {k}: " + ' '.join(f'{v * 1e6:+.1f}' for v in q) + f" | x {E[k][0]:+.2e} = {-21600 * E[k][0]:+.3f} MHz, odch. std {x[w].std():.0e}, J - 2 {E[k][1]:+.1e} | {'ok' if ok else 'STOP'}")
H['j'] = all(abs(v[1]) <= .002 for v in E.values()); H['z'] = all(abs(E[f'{a}_{c}'][0]) <= .003 for a in 'ZY' for c in ('F0', 'F1')); H['s'] = all(abs(v) <= 2e-5 for a in 'ZY' for c in ('F0', 'F1') for v in E[f'{a}_{c}'][2][8:])
H['b'] = all(abs(E[f'B_{c}'][0]) <= .003 for c in ('F0', 'F1')); H['f'] = all(abs(E[f'{a}_F0'][0] - E[f'{a}_F1'][0]) <= 1e-5 for a in 'ZYB')
for q in 'hjzsbf': pr(f"H1109{q}: {'TAK' if H[q] else 'NIE'}")
