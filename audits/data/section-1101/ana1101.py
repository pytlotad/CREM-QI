# Audit 1101: rules H1101a, o, d, c (prereg1101.txt).  MEM=<compiled mem1101.cpp> python3 -B ana1101.py [DRY=1: only GAM 1e-5]
# Continuation GAM 1e-5 -> 1e-6 -> 1e-7 -> 1e-8 (3D) -> 1 / (2 tau): start L = linear extrapolation in GAM of the two previous points.  H0 0.00125.
import os, math, subprocess
from concurrent.futures import ThreadPoolExecutor
from mpmath import mp, mpf, sqrt as ms, quad, inf, exp
mp.dps = 30; mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu); AT = 2.4188843265864e-17; DRY = os.environ.get('DRY')
Dd = lambda n, J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
# tau 3D: exact hydrogen E1 (reference for E1 rates); circular states 3d -> 2p: A = (4/3) alpha^3 w^3 (l / (2 l + 1)) I^2 mu-scaled, l = 2
R21 = lambda r: r * exp(-r / 2) / (2 * ms(6)); R32 = lambda r: 4 / (81 * ms(30)) * r ** 2 * exp(-r / 3); I = quad(lambda r: r ** 3 * R21(r) * R32(r), [0, 10, 40, inf]); w = mpf(5) / 72
A3 = float(mpf(4) / 3 / mpf('137.035999177') ** 3 * w ** 3 * mpf(2) / 5 * I ** 2) * mu / AT
R10 = lambda r: 2 * exp(-r); I2 = quad(lambda r: r ** 3 * R10(r) * R21(r), [0, 10, 40, inf]); A2 = float(mpf(4) / 3 / mpf('137.035999177') ** 3 * (mpf(3) / 8) ** 3 / 3 * I2 ** 2) * mu / AT
TAU = {2: 1.600e-9, 3: 1 / A3}; GG = {n: AT / (2 * TAU[n]) for n in TAU}
def lock(n, g, k, L0):
    T = 2 * math.pi * n ** 3 / mu; s = (g / 1e-3) ** 2; e = math.sqrt(1 - ((n - 1) / n) ** 2); x = [n, L0, mu, 137, -.5, k2, 2, .2, g, .3 * T, math.ceil(n * n / mu * (1 + e) + 7), .00125, 0, -2.001089234e-07 * k * s, -2.001089234e-06 * s]
    o = subprocess.run([os.environ['MEM']] + [repr(float(z)) for z in x] + ['2', '1', '12', repr(2e-5 * g)], capture_output=True, text=True, check=True, env={**os.environ, 'RCOR': '0'}).stdout.splitlines(); t = [l for l in o if l[0].isdigit()][-1].split()
    J, L = float(t[2]), float(t[4]); return dict(g=g, L=L - n + 1, J=J - n, D=float(t[8]) * HA, dev=Dd(n, n, n - 1) - Dd(n, J, L) - float(t[8]) * HA, r=float(t[11]))
def chain(a):
    n, k = a; gs = [1e-5, 1e-6, 1e-7] + ([1e-8] if n == 3 else []) + [GG[n]]; o = []
    for i, g in enumerate(gs[:1] if DRY else gs):
        st = -.04 * g if not o else o[-1]['L'] if i == 1 else o[-1]['L'] + (o[-1]['L'] - o[-2]['L']) / (o[-1]['g'] - o[-2]['g']) * (g - o[-1]['g'])
        if i == 1: st = o[0]['L'] + .04 * (o[0]['g'] - g)
        o.append(lock(n, g, k, n - 1 + st))
    return o
job = [(2, .5), (2, 1.), (3, .5), (3, 1.)]
with ThreadPoolExecutor(4) as ex: X = dict(zip(job, ex.map(chain, job)))
print(f'A 2p {A2:.5e} 1/s (QM, kontrola; pomiar 1 / 1,600 ns = {1 / 1.6e-9:.4e}); A 3d {A3:.5e} 1/s, tau 3D {1e9 / A3:.3f} ns; GAM 2P {GG[2]:.4e}, 3D {GG[3]:.4e} j.a.; GAM / pi {GG[2] / AT / math.pi / 1e6:.2f} / {GG[3] / AT / math.pi / 1e6:.2f} MHz')
for (n, k), o in X.items():
    for r in o: print(f"  {n}{'SPD'[n - 1]} k {k} GAM {r['g']:.3e}: L - Lq {r['L']:+.5e}  J - n {r['J']:+.2e}  D {r['D']:+.2e}  odchylka {r['dev']:+.3e} MHz  ostatni krok dL {r['r']:+.0e}")
if DRY: raise SystemExit
H = {}; E = lambda n: [X[n, .5][-1]['dev'], X[n, 1.][-1]['dev'], 2 * X[n, .5][-1]['dev'] - X[n, 1.][-1]['dev']]
H['a'] = all(abs(X[q][-1]['L']) <= 1e-6 and abs(X[q][-1]['J']) <= 1e-8 and abs(X[q][-1]['r']) <= 1e-2 * GG[q[0]] for q in job)
for c, n in (('o', 2), ('d', 3)): v = E(n); H[c] = H['a'] and all(abs(z) <= .015 for z in v); print(f"{n}{'SPD'[n - 1]}: odchylka rozszczepienia k 0,5 / 1 / -> 0: " + ' / '.join(f'{z:+.2e}' for z in v) + ' MHz')
for q in 'aod': print(f"H1101{q}: {'TAK' if H[q] else 'NIE'}")
