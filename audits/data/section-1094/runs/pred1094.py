# Audit 1094: deformable-orbit lock model (orb1094.cpp).  Part A: known archives 1065 / 1066 (2P1/2, XROT 0; postdiction, fixed pericentre angle 0).
# Part B: prediction written BEFORE the runs.  env KIN = compiled orb1094.cpp.  Level: D = Sommerfeld(J, L) + field part D_def of the model.
import os, sys, math, json, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..', '..', 'section-1089', 'runs')); import gridmodel as gm
from mpmath import mpf, mp, sqrt as ms
KIN = os.environ['KIN']; OUT = open(os.path.join(D, '..', 'out', 'pred1094.txt'), 'w')
def pr(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
MP = 1836.15267343; mu = MP / (MP + 1); C = 137.0; G2 = 2.00231930436; kap2 = (G2 / 2 - .5) * MP / (MP + 1) + (G2 / 2) / (MP + 1); T = 2 * math.pi * 8 / mu; KP0 = -2.001089234e-07
mp.dps = 30; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu)
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
def lock(k, q, GAM, DX, s, XR, DEF=1):
    a = [1.99997, 1.0, mu, C, -.5, kap2, 2.0, DX, GAM, .3 * T, 15, .005, 0, KP0 * k * s, KP0 * q * s]
    t = subprocess.run([KIN] + [repr(float(x)) for x in a] + [str(XR), str(DEF), '9', '1e-8'], capture_output=True, text=True, check=True).stdout.splitlines()[-1].split()
    return dict(J=float(t[2]) - 2, L=float(t[4]) - 1, p=float(t[6]), D=float(t[8]) * HA, nxt=[float(t[10]), float(t[11])])
ks = (('k05', .5), ('k10', 1.), ('k20', 2.)); jA = [(q, kt, k) for q in (10, 30, 100) for kt, k in ks]
jB = [('A', 10, 'k05', .5, 1), ('A', 10, 'k10', 1., 1), ('B', 10, 'k05', .5, 0), ('C', 100, 'k05', .5, 1)]
with ThreadPoolExecutor(4) as ex:
    fA = [ex.submit(lock, k, q, 1e-3, .4, 1., 0) for q, kt, k in jA]; fB = [ex.submit(lock, k, q, 5e-4, .2, .25, x) for a, q, kt, k, x in jB]; f0 = ex.submit(lock, .5, 10, 5e-4, .2, .25, 1, 0)
RA = {f'q{q}_{kt}': f.result() for (q, kt, k), f in zip(jA, fA)}; RB = {f'{a}_q{q}_{kt}': f.result() for (a, q, kt, k, x), f in zip(jB, fB)}; z = f0.result()
pr('=== A: 1065 / 1066 (2P1/2, GAM 1e-3, DX 0,4) model ===')
for k, r in RA.items(): pr(f"  {k}: L-1 {r['L']:+.3e} J-2 {r['J']:+.3e} p {r['p']:+.3e} D_def {r['D']:+.3f} MHz | reszta {r['nxt']}")
pr('=== B: PROGNOZA (GAM 5e-4, DX 0,2, KAPPA / KAPR x 0,25) ==='); d1 = Dd(2, 1); dir2 = Dd(2, 2) - d1
yc = gm.Ring(2, mu, 2.0, .2, 5e-4, H=.005, TAUEX=.3 * T, BOX=math.ceil(4 / mu + 7)).lock(); c3 = Dd(2 + yc, 2 + yc) - Dd(2, 2)
pr(f'  Dirac (mu, bez a_e) {dir2:.3f} MHz | 2P3/2: J = L = 2 {yc:+.4e} -> {c3:+.4f} MHz | kontrola DEF 0: L-1 {z["L"]:+.3e} J-2 {z["J"]:+.3e} D_def {z["D"]:+.4f} MHz')
for k, r in RB.items(): r['dLJ'] = Dd(2 + r['J'], 1 + r['L']) - d1; r['tot'] = c3 - r['dLJ'] - r['D']; pr(f"  {k}: L-1 {r['L']:+.3e} J-2 {r['J']:+.3e} p {r['p']:+.3e} | poziom 2P1/2: punkt (J, L) {r['dLJ']:+.3f}, D_def {r['D']:+.3f} | odchylka rozszczepienia {r['tot']:+.3f} MHz | reszta {r['nxt']}")
k0 = 2 * RB['A_q10_k05']['tot'] - RB['A_q10_k10']['tot']; pr(f'  A k -> 0: odchylka {k0:+.3f} MHz')
json.dump(dict(A=RA, B=RB, yc=yc, c3=c3, dirac=dir2, k0=k0), open(os.path.join(D, '..', 'out', 'pred1094.json'), 'w'), indent=1)
