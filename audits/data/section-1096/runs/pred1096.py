# Audit 1096: model (orb1094 with RCOR switch) for 2P1/2 with XROT 1 and RCOR 0 against GAM (couplings ~ GAM^2), and 2P3/2 (gridmodel.Ring).  Before the runs.
# env KIN = compiled ../../section-1094/runs/posthoc_orb1094.cpp
import os, sys, math, json, subprocess
from concurrent.futures import ThreadPoolExecutor
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..', '..', 'section-1089', 'runs')); import gridmodel as gm
from mpmath import mpf, mp, sqrt as ms
mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); mp.dps = 30; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu); T = 2 * math.pi * 8 / mu
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
OUT = open(os.path.join(D, '..', 'out', 'pred1096.txt'), 'w')
def pr(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
def lock(a):
    g, k, rc = a; s = (g / 1e-3) ** 2; x = [1.99999, .99997, mu, 137, -.5, k2, 2, .2, g, .3 * T, 15, .005, 0, -2.001089234e-07 * k * s, -2.001089234e-06 * s]
    t = subprocess.run([os.environ['KIN']] + [repr(float(z)) for z in x] + ['1', '1', '9', '1e-8'], capture_output=True, text=True, check=True, env={**os.environ, 'RCOR': str(rc)}).stdout.splitlines()[-1].split()
    return dict(J=float(t[2]) - 2, L=float(t[4]) - 1, p=float(t[6]), D=float(t[8]) * HA, nxt=[float(t[10]), float(t[11])])
A = [(g, k, 0) for g in (2.5e-4, 5e-4, 1e-3) for k in (.5, 1.)]; R = {}
with ThreadPoolExecutor(4) as ex: rs = list(ex.map(lock, A))
for a, r in zip(A, rs):
    g, k, rc = a; r['pkt'] = Dd(2 + r['J'], 1 + r['L']) - Dd(2, 1)
    y = gm.Ring(2, mu, 2.0, .2, g, H=.005, TAUEX=.3 * T, BOX=math.ceil(4 / mu + 7)).lock(); r['yc'] = y; r['c3'] = Dd(2 + y, 2 + y) - Dd(2, 2); r['tot'] = r['c3'] - r['pkt'] - r['D']; R[f'{g}_{k}'] = r
    pr(f"GAM {g} k {k} RCOR {rc}: L-1 {r['L']:+.3e} J-2 {r['J']:+.3e} p {r['p']:+.3e} | 2P1/2 punkt {r['pkt']:+.3f} D_def {r['D']:+.3f} | 2P3/2 {y:+.2e} {r['c3']:+.4f} | odchylka 2P {r['tot']:+.3f} MHz | reszta {r['nxt']}")
for g in (2.5e-4, 5e-4, 1e-3): v = 2 * R[f'{g}_0.5']['tot'] - R[f'{g}_1.0']['tot']; R[f'{g}_k0'] = v; pr(f"GAM {g}: k -> 0 {v:+.3f} MHz")
json.dump(R, open(os.path.join(D, '..', 'out', 'pred1096.json'), 'w'), indent=1)
