# Audit 1096 part B: model with both fields in the apsis frame (orb1096 XROT 2, RCOR 0): 2P1/2 (GAM 1e-3 / 5e-4) and 3D3/2 (GAM 5e-4); 2P3/2, 3D5/2 from gridmodel.Ring.
# k -> 0 linear from k 0.5 / 1.  The electron anomalous phase is added as its level shift (1095).  Before the runs.  env KIN = compiled orb1096.cpp
import os, sys, math, json, subprocess
from concurrent.futures import ThreadPoolExecutor
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..', '..', 'section-1089', 'runs')); import gridmodel as gm
from mpmath import mpf, mp, sqrt as ms
mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); mp.dps = 30; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu)
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
OUT = open(os.path.join(D, '..', 'out', 'pred1096b.txt'), 'w')
def pr(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
def lock(a):
    n, g, k = a; L = n - 1; e = math.sqrt(1 - (L / n) ** 2); T = 2 * math.pi * n ** 3 / mu; s = (g / 1e-3) ** 2; x = [n - 2e-6, L - 3e-6, mu, 137, -.5, k2, 2, .2, g, .3 * T, math.ceil(n * n / mu * (1 + e) + 7), .005, 0, -2.001089234e-07 * k * s, -2.001089234e-06 * s]
    t = subprocess.run([os.environ['KIN']] + [repr(float(z)) for z in x] + ['2', '1', '9', '1e-8'], capture_output=True, text=True, check=True, env={**os.environ, 'RCOR': '0'}).stdout.splitlines()[-1].split()
    return dict(J=float(t[2]) - n, L=float(t[4]) - L, p=float(t[6]), D=float(t[8]) * HA, nxt=[float(t[10]), float(t[11])])
A = [(3, 5e-4, .5), (3, 5e-4, 1.), (2, 5e-4, .5), (2, 5e-4, 1.), (2, 1e-3, .5), (2, 1e-3, 1.)]; R = {}
with ThreadPoolExecutor(4) as ex: rs = list(ex.map(lock, A))
for a, r in zip(A, rs):
    n, g, k = a; T = 2 * math.pi * n ** 3 / mu; r['pkt'] = Dd(n + r['J'], n - 1 + r['L']) - Dd(n, n - 1); y = gm.Ring(n, mu, 2.0, .2, g, H=.005, TAUEX=.3 * T, BOX=math.ceil(n * n / mu + 7)).lock(); r['yc'] = y; r['c3'] = Dd(n + y, n + y) - Dd(n, n); r['tot'] = r['c3'] - r['pkt'] - r['D']; R[f'{n}_{g}_{k}'] = r
    pr(f"n {n} GAM {g} k {k}: L-Lq {r['L']:+.3e} J-n {r['J']:+.3e} p {r['p']:+.3e} | poziom dolny: punkt {r['pkt']:+.3f} D_def {r['D']:+.3f} | kolowy {y:+.2e} {r['c3']:+.4f} | odchylka rozszczepienia {r['tot']:+.3f} MHz | reszta {r['nxt']}")
for n, g in ((3, 5e-4), (2, 5e-4), (2, 1e-3)): v = 2 * R[f'{n}_{g}_0.5']['tot'] - R[f'{n}_{g}_1.0']['tot']; R[f'{n}_{g}_k0'] = v; pr(f"n {n} GAM {g}: k -> 0 {v:+.3f} MHz")
json.dump(R, open(os.path.join(D, '..', 'out', 'pred1096b.json'), 'w'), indent=1)
