# Audit 1143: S states of the Dirac-Coulomb-Pauli equation (dp1098.py) with a FINITE proton: uniform sphere of radius R (a.u.).
#   V = -1/r (r >= R), -(3 R^2 - r^2)/(2 R^3) (r < R);  field E = -V' = 1/r^2 (r >= R), r/R^3 (r < R).
#   In x = ln r:  G' = (-K + c r E) G + (r (e + 2 C^2) - r V) / C F,   F' = (K - c r E) F - (r e - r V) / C G,   c = a / (2 C^2)   (dp1098: r E = 1/r, -r V = 1).
#   Regular start inside the sphere at r0 = R / 1e4:  G ~ r^|K| (K = -1: G = r, F ~ r^2), small component from the series.
# Shift / law with law = a s / (n^3 C^2 L (L - s)) (1098 (5), infinite proton mass; units mass 1), relative to the a = 0 level at the same R.
import sys, os, math, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'section-1098'))
import dp1098 as d
def level(n, K, C, a, R, e0, w):
    if R == 0: return d.level(n, K, C, a, e0, w)
    c = a / (2 * C * C); rm = n * n * 1.0; Rout = 12. * n * n + 25 * n
    def VE(r): return (-1 / r, 1 / r ** 2) if r >= R else (-(3 * R * R - r * r) / (2 * R ** 3), r / R ** 3)
    def f(x, y, e):
        r = math.exp(x); V, E = VE(r); t = c * r * E
        return [(-K + t) * y[0] + r * (e + 2 * C * C - V) / C * y[1], (K - t) * y[1] - r * (e - V) / C * y[0]]
    r0 = R * 1e-4; V0 = -1.5 / R
    if K < 0: y0 = [1., -r0 * (e0 - V0) / (C * (1 - 2 * K))]       # G = r^|K|, F/G = -(e - V0) r / (C (2|K| + 1)) to leading order
    else: y0 = [r0 * (e0 + 2 * C * C - V0) / (C * (1 + 2 * K)), 1.]
    def mis(e):
        k = dict(method='DOP853', rtol=1e-13, atol=1e-300, args=(e,)); o = list(y0); x0 = math.log(r0)
        pts = sorted({x0, math.log(R), *np.linspace(math.log(R), math.log(rm), 12)})
        for p, q in zip(pts[:-1], pts[1:]): o = solve_ivp(f, (p, q), o, **k).y[:, -1]; o = o / np.abs(o).max()
        lam = math.sqrt(-2 * e - (e / C) ** 2); i = np.array([1., -lam * C / (e + 2 * C * C)]); X = np.linspace(math.log(Rout), math.log(rm), 12)
        for p, q in zip(X[:-1], X[1:]): i = solve_ivp(f, (p, q), i, **k).y[:, -1]; i = i / np.abs(i).max()
        return (o[0] * i[1] - o[1] * i[0]) * C
    return brentq(mis, e0 - w, e0 + w, xtol=1e-17, rtol=1e-15)
if __name__ == '__main__':
    C = 137.; u = 1 / C ** 2; out = []
    def ratio(n, l, j, a, R):
        L = j + .5; s = j - l; K = -L if s > 0 else L; law = s * 2 / (2 * n ** 3 * L * (L - s))
        D0 = d.ES(n, L, C); e0 = level(n, K, C, 0., R, D0, .05 * u); e1 = level(n, K, C, a, R, e0, 6 * abs(a * law * u)); return (e1 - e0) / (a * law * u), e0
    for R in (0., 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
        row = []
        for a in (+.1, -.001, -.1, -.5):
            r, e0 = ratio(2, 0, .5, a, R); row.append(r)
        rp, _ = ratio(2, 1, .5, -.5, R); r0p, _ = ratio(2, 1, .5, -.5, 0.) if R else (rp, 0)
        print(f"R {R:.0e}  (R / |c(a=-0,5)| = {R / (0.5 / (2 * C * C)):.2e})  2S1/2 przesuniecie/prawo  a +0,1: {row[0]:.5f}  a -0,001: {row[1]:.5f}  a -0,1: {row[2]:.5f}  a -0,5: {row[3]:+.5f} | 2P1/2 a -0,5: {rp:.6f} (punkt {r0p:.6f})", flush=True)
