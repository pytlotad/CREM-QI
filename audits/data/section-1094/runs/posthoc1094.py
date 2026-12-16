# Audit 1094 post hoc (model only, no runs): XROT 1 with RCOR 1 / 0 for 2P1/2 (q 10 k 0.5 / 1, q 100 k 0.5) and 3D3/2 (q 10 k 0.5 / 1).  KIN = posthoc_orb1094.cpp.
import os, math, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from mpmath import mpf, mp, sqrt as ms
mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); mp.dps = 30; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu)
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
def f(a):
    n, L, e, q, k, rc = a; T = 2 * math.pi * n ** 3 / mu; x = [n - 3e-5, L, mu, 137, -.5, k2, 2, .2, 5e-4, .3 * T, math.ceil(n * n / mu * (1 + e) + 7), .005, 0, -5.0027230850e-08 * k, -5.0027230850e-08 * q]
    t = subprocess.run([os.environ['KIN']] + [repr(float(z)) for z in x] + ['1', '1', '9', '1e-8'], capture_output=True, text=True, check=True, env={**os.environ, 'RCOR': str(rc)}).stdout.splitlines()[-1].split(); J, l, d = float(t[2]), float(t[4]), float(t[8]) * HA
    return f"n {n} L {L} q {q} k {k} RCOR {rc}: L-Lq {l - L:+.3e} J-n {J - n:+.3e} poziom (J, L) {Dd(J, l) - Dd(n, L):+.3f} D_def {d:+.3f} -> odchylka rozszczepienia od tego stanu {-(Dd(J, l) - Dd(n, L) + d):+.3f} MHz"
J = [(n, L, e, q, k, rc) for n, L, e, qs in ((2, 1, .8660254, ((10, .5), (10, 1.), (100, .5))), (3, 2, .745356, ((10, .5), (10, 1.)))) for q, k in qs for rc in (1, 0)]
with ThreadPoolExecutor(4) as ex: print('\n'.join(ex.map(f, J)))
