# Audit 1098 part A: levels of the Dirac-Coulomb equation with a Pauli term a = g / 2 - 1 (no expansion in a), compared with the derived law
#   E(g) = E(2) + (g - 2) [E_S(L) - E_S(L - s)]  ->  shift a s / (n^3 C^2 L (L - s)),  L = j + 1/2, s = j - l;  and at g = 1 with the spinless (Klein-Gordon) level.
# Units: mass 1, V = -1/r, C = 137 x 1, 2, 4.  Radial equations (t = a / (2 C^2 r^2), fixed by the Thomas-BMT coefficient (g - 1) / (2 C^2) V'/r L.S):
#   G' = (-K/r + t) G + (e + 2 C^2 + 1/r) / C F,   F' = (K/r - t) F - (e + 1/r) / C G.      argument "test": a = 0 only
import sys, os, math, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from mpmath import mp, mpf, sqrt as ms
mp.dps = 30; R0F = float(os.environ.get('R0F', 25))
def ES(n, x, C): al = 1 / mpf(C); return float(mpf(C) ** 2 * ((1 + al ** 2 / (mpf(n) - mpf(x) + ms(mpf(x) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1))
def level(n, K, C, a, e0, w):
    c = a / (2 * C * C); rm = n * n * 1.0; R = 12. * n * n + 25 * n
    def f(x, y, e): r = math.exp(x); t = c / r; return [(-K + t) * y[0] + (r * (e + 2 * C * C) + 1) / C * y[1], (K - t) * y[1] - (r * e + 1) / C * y[0]]
    if a == 0:
        r0 = 1e-9; g = math.sqrt(K * K - 1 / C ** 2); y0 = [1., -1 / (C * (g - K))] if K < 0 else [1. / (C * (g + K)), 1.]
    else:
        r0 = abs(c) / R0F; q = 2 * c / r0 - 2 * K; y0 = [1., -1 / (C * q)] if c > 0 else [-(1 + 2 * C * C * r0) / (C * q), 1.]
    def mis(e):
        k = dict(method='DOP853', rtol=1e-13, atol=1e-300, args=(e,)); o = y0; x = math.log(r0); X = np.linspace(x, math.log(rm), 12)
        for p, q_ in zip(X[:-1], X[1:]): o = solve_ivp(f, (p, q_), o, **k).y[:, -1]; o = o / np.abs(o).max()
        lam = math.sqrt(-2 * e - (e / C) ** 2); i = np.array([1., -lam * C / (e + 2 * C * C)]); X = np.linspace(math.log(R), math.log(rm), 12)
        for p, q_ in zip(X[:-1], X[1:]): i = solve_ivp(f, (p, q_), i, **k).y[:, -1]; i = i / np.abs(i).max()
        return (o[0] * i[1] - o[1] * i[0]) * C
    return brentq(mis, e0 - w, e0 + w, xtol=1e-17, rtol=1e-15)
ST = [(2, 'S', 0, .5), (2, 'P', 1, .5), (2, 'P', 1, 1.5), (3, 'S', 0, .5), (3, 'P', 1, .5), (3, 'P', 1, 1.5), (3, 'D', 2, 1.5), (3, 'D', 2, 2.5), (4, 'F', 3, 2.5), (4, 'F', 3, 3.5)]
if __name__ == '__main__':
    test = 'test' in sys.argv; ok1 = ok2 = ok3 = True
    for n, nm, l, j in ST:
        L = j + .5; s = j - l; K = -L if s > 0 else L; out = []
        for C in (137., 274., 548.):
            u = 1 / C ** 2; D0 = ES(n, L, C); w = .02 * u
            if test: out.append((level(n, K, C, 0., D0, .4 * u) - D0) / u); continue
            law = s * 2 / (2 * n ** 3 * L * (L - s)); r = [level(n, K, C, 0., D0, w)]
            for a in (.00115965, -.5): r.append(level(n, K, C, a, r[0], 4 * abs(a * law * u)))   # after the prereg: window centred on the a = 0 level, not on the law
            kg = ES(n, L - s, C); out.append(((r[1] - r[0]) / (.00115965 * u) / law, (r[2] - r[0]) / (-.5 * u) / law, (r[2] - kg) / u / abs(.5 * law)))
        lab = f'{n}{nm}{int(2 * j)}/2'
        if test: print(lab, 'a = 0, blad poziomu w jedn. alfa^2:', ' '.join(f'{x:+.1e}' for x in out)); continue
        x1, x2, x3 = zip(*out); g = lambda v: ' '.join(f'{z:.6f}' for z in v)
        print(f"{lab} L {L:.0f} s {s:+.1f}: przesuniecie / prawo  a = a_e: {g(x1)} | g = 1: {g(x2)} | (poziom g = 1 - poziom bez spinu) / |przesuniecie|: " + ' '.join(f'{z:+.1e}' for z in x3) + f" | przy s/L^2 byloby {(L - s) / L:.3f}, przy s/(L - s)^2 {L / (L - s):.3f}", flush=True)
        tol = 1e-2 if l == 0 else 1e-3; ok1 &= abs(x1[2] - 1) <= tol; ok2 &= abs(x2[2] - 1) <= tol; ok3 &= abs(x3[2]) <= tol
    if not test: print('=== WERDYKTY ==='); print('H1098a:', 'TAK' if ok1 else 'NIE'); print('H1098b:', 'TAK' if ok2 and ok3 else 'NIE')
