# Audit 1100 post hoc (after the verdicts): why L leaves the lock at GAM = A / 2.  (1) step H0 of the phase quadrature: offset of L at GAM -> 0; (2) root search started at that offset;
# (3) scan of the chi phase mismatch.  RK step 0.00125 (memh: D floor 0).  MEM=<memh> python3 -B posthoc1100.py
import os, math, subprocess
from concurrent.futures import ThreadPoolExecutor
from mpmath import mp, mpf, sqrt as ms
mp.dps = 30; mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu); T = 16 * math.pi / mu; GA = 2.4188843265864e-17 / 3.2e-9
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
def lock(g, k, H, off):
    s = (g / 1e-3) ** 2; x = [2 - 18. * g * g, 1 + off - .04 * g, mu, 137, -.5, k2, 2, .2, g, .3 * T, 15, H, 0, -2.001089234e-07 * k * s, -2.001089234e-06 * s]
    o = subprocess.run([os.environ['MEM']] + [repr(float(z)) for z in x] + ['2', '1', '12', repr(2e-5 * g)], capture_output=True, text=True, check=True, env={**os.environ, 'RCOR': '0'}).stdout.splitlines(); t = [l for l in o if l[0].isdigit()][-1].split()
    J, L = float(t[2]), float(t[4]); return L - 1, J - 2, Dd(2, 1) - Dd(J, L) - float(t[8]) * HA, float(t[11])
print('H0 | GAM 1e-5 i 1e-6 -> przesuniecie L przy GAM -> 0 | GAM = A / 2 ze startem w tym przesunieciu: L - 1, (L - 1 - przes.) / GAM, J - 2, odchylka k 0,5 / 1 / -> 0 MHz, ostatni krok dL')
def row(H):
    a, b = lock(1e-5, .5, H, 6e-8)[0], lock(1e-6, .5, H, 6e-8)[0]; off = b - (a - b) / 9
    c = [lock(1e-7, k, H, off) for k in (.5, 1.)]; off2 = c[0][0] + .04e-7; r = [lock(GA, k, H, off2) for k in (.5, 1.)]
    return H, a, b, off, c, r
with ThreadPoolExecutor(3) as ex:
    for H, a, b, off, c, r in ex.map(row, (.005, .0025, .00125)):
        print(f'{H}: L-1 {a:+.4e} {b:+.4e} -> {off:+.3e} | 1e-7: L-1 {c[0][0]:+.4e} odch {c[0][2]:+.2e} / {c[1][2]:+.2e} (krok {c[0][3]:+.0e}) | A/2: {r[0][0]:+.5e}, {(r[0][0] - off) / GA:+.3f}, {r[0][1]:+.2e}, {r[0][2]:+.3e} / {r[1][2]:+.3e} / {2 * r[0][2] - r[1][2]:+.3e}, {r[0][3]:+.0e} / {r[1][3]:+.0e}')
