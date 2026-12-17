# Audit 1102: rules H1102c, g, l, v, w (prereg1102.txt).  F=<compiled force1102.cpp> python3 -B ana1102.py [DRY=1]
import os, math, subprocess, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
from mpmath import mp, mpf, sqrt as ms
mp.dps = 30; mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu); T = 16 * math.pi / mu; AT = 2.4188843265864e-17; TAU = 1.6e-9 / AT; GA = 1 / (2 * TAU); DRY = os.environ.get('DRY'); pr = lambda s: print(s, flush=True); H = {}
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
def lock(a):
    form, U, UX, g, W = a; x = [2, 1 + 3.1e-8 - (.04 * g if form == 0 else 0), mu, 137, -.5, k2, W, W / 10, g, .3 * T, 15, .00125, 0, -U, -UX]
    o = subprocess.run([os.environ['F']] + [repr(float(z)) for z in x] + ['2', '1', '12', repr(2e-5 * g)], capture_output=True, text=True, env={**os.environ, 'RCOR': '0', 'FORM': str(form)})
    if o.returncode: return None
    o = o.stdout.splitlines(); t = [l for l in o if l[0].isdigit()][-1].split(); c = [float(z) for z in [l for l in o if l.startswith('COS')][0].split()[1:]]; J, L, r = float(t[2]), float(t[4]), float(t[11])
    return dict(J=J - 2, L=L - 1, r=r, c=c, dev=Dd(2, 1) - Dd(J, L) - float(t[8]) * HA, V=-HA * (U * (c[0] - 1) + UX * (c[1] - 1)), ok=abs(r) <= 1e-2 * g and abs(L - 1) <= 1e-5 and abs(J - 2) <= 1e-5)
def mp_(n, g, U, t, form='P', N=200):   # lap map on a ring: Z = field of the past laps at the particle, phase relative to the clock
    Tn = 2 * math.pi * n ** 3 / mu; K = int(t / Tn); J = n + np.linspace(-.45, .45, N); Z = np.zeros(N, complex); q = math.exp(-g * Tn); kap = .2 * g * g / mu * math.exp(-(2 / n) ** 2 / 2); s = np.zeros(N); m = 0
    for k in range(K):
        Z = (q * Z + 1) * np.exp(-2j * np.pi * J); A = np.abs(Z); f = U * Z.imag / np.where(A > 1e-12, A, 1) if form == 'P' else kap * Z.imag; J = J + Tn * n * f
        if k >= .9 * K: s += J; m += 1
    d = np.abs(s / m - n); return float(np.mean(d <= .01)), float(np.median(d))
if DRY: pr(mp_(1, 0, 1e-3, 3e4)); pr(mp_(2, GA, 1e-3, 3e4)); raise SystemExit
t0 = TAU / 10; pr(f'=== H1102g (GLOWNA G): mapa obiegow, J startowe n +- 0,45 (200), czas tau(2P) / 10 = {t0:.2e} j.a.; ulamek wychwytu |J - n| <= 0,01, mediana |J - n| ===')
Us = [1e-9, 1e-8, 1e-7, 1e-6, 1e-5]; C = {}
for n, g in ((1, 0.), (2, GA)):
    for U in Us: C[n, U] = mp_(n, g, U, t0); pr(f'  n {n} GAM {g:.2e} P U0 {U:.0e}: {C[n, U][0]:.3f}, {C[n, U][1]:.1e}')
    C[n, 'K'] = mp_(n, g, 0, t0, 'K'); pr(f"  n {n} GAM {g:.2e} dawna sila: {C[n, 'K'][0]:.3f}, {C[n, 'K'][1]:.1e}")
H['g'] = all(C[n, 1e-6][0] >= .95 and C[n, 'K'][0] <= .05 for n in (1, 2))
jobs = [(0, 1e-11, 2e-10, 1e-5, 2.), (1, 1e-8, 1e-8, GA, 2.), (1, 1e-7, 1e-7, GA, 2.), (1, 1e-6, 1e-6, GA, 2.), (1, 1e-5, 1e-5, GA, 2.), (1, 1e-6, 1e-6, 1e-6, 2.), (2, 1e-8, 1e-8, GA, 2.), (2, 1e-6, 1e-6, GA, 2.), (1, 1e-6, 1e-6, GA, 1.), (1, 1e-6, 1e-6, GA, .5), (1, 1e-6, 1e-6, GA, .25)]
with ThreadPoolExecutor(4) as ex: X = dict(zip(jobs, ex.map(lock, jobs)))
a = X[jobs[0]]; b = None
if a: # old force rewritten as N: U = KAPPA <|psi|>
    import re; m = None
    src = subprocess.run([os.environ['F']] + [repr(float(z)) for z in [2 + a['J'], 1 + a['L'], mu, 137, -.5, k2, 2., .2, 1e-5, .3 * T, 15, .00125, 0, -1e-30, -1e-30]] + ['2', '1', '1', '1'], capture_output=True, text=True, env={**os.environ, 'RCOR': '0', 'FORM': '2'}).stdout; cn = [float(z) for z in src.splitlines()[-1].split()[1:]]
    b = lock((2, 1e-11 * a['c'][0] / cn[0], 2e-10 * a['c'][1] / cn[1], 1e-5, 2.))
H['c'] = bool(a and b) and abs(a['L'] - b['L']) <= 1e-9 and abs(a['dev'] - b['dev']) <= 1e-3; pr(f'=== H1102c kontrola: dawna sila = postac N z U0 = KAPPA <|psi|> ===\n  {a}\n  {b}')
pr('=== 2P1/2 (elipsa): odchylka linii 2P3/2 - 2P1/2 [MHz]; mech = energia mechaniczna (odczyt dotychczasowy), V = U0 (1 - <cos>) ===')
for j in jobs[1:]:
    r = X[j]; nm = f"  {'0PN'[j[0]]} U0 {j[1]:.0e} GAM {j[3]:.2e} W {j[4]}: "; pr(nm + ('BLAD' if not r else f"{'blokada' if r['ok'] else 'BRAK BLOKADY'} L - 1 {r['L']:+.3e} J - 2 {r['J']:+.2e} | mech {r['dev']:+.3e} | V {r['V']:+.3e} | <cos> psi {r['c'][0]:.5f} chi {r['c'][1]:.5f}"))
r0, r1 = X[jobs[1]], X[jobs[3]]; ok = bool(r0 and r1 and r0['ok'] and r1['ok'])
H['l'] = ok and abs(r1['dev'] - r0['dev']) <= .015 and abs(r1['dev']) <= .015; H['v'] = ok and abs(r1['dev'] + r1['V']) <= .015
r2 = X[jobs[-1]]; H['w'] = bool(r2 and r2['ok']) and 2 - sum(r2['c']) <= 1e-3
if ok: pr(f"  okno: V w energii -> U0 <= {1e-6 * .015 / abs(r1['V']):.1e} Ha; tylko mech -> nachylenie {(r1['dev'] - r0['dev']) / 1e-6:+.2e} MHz / Ha (U0 <= {.015e-6 / max(abs(r1['dev'] - r0['dev']), 1e-9):.1e} Ha)")
for q in 'cglvw': pr(f"H1102{q}: {'TAK' if H[q] else 'NIE'}")
