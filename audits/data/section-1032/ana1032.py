#!/usr/bin/env python3
# Audit 1032: Rivas's spinning electron (J. Phys. A 36, 4703 (2003), arXiv:physics/0112005), free relativistic charge circle
# boosted with V perpendicular to S; centre of mass q from Rivas's eq. (28) (c = 1, R = 1); lab-time average delta = <r - q>.
# kappa = delta_y / (R V / c), with delta = kappa S x V / (m c^2) (S = +z, S/(m c) = R).  Dirac spin-orbit with Thomas needs -1/2.
import os
from mpmath import mp, mpf, cos, sin, sqrt, pi, quad, matrix
mp.dps = 40
D = os.path.dirname(os.path.abspath(__file__))
out = []
def P(s): out.append(s); print(s)

def worldline(V):
    g = 1 / sqrt(1 - V * V)
    # rest frame: S = +z, m c^2 r = S x v -> clockwise: r' = (cos s, -sin s), v' = (-sin s, -cos s), |v'| = c = 1, R = 1
    def lab(s):   # returns lab (t, x, y) and derivatives wrt s up to 4th order (analytic)
        xs = [cos(s), -sin(s), -cos(s), sin(s), cos(s)]          # x'(s) and derivatives
        ys = [-sin(s), -cos(s), sin(s), cos(s), -sin(s)]
        ts = [s, 1, 0, 0, 0]
        T = [g * (ts[k] + V * xs[k]) for k in range(5)]
        X = [g * (xs[k] + V * ts[k]) for k in range(5)]
        Y = ys
        return T, X, Y
    return g, lab

def lab_derivs(T, F):
    # derivatives d^k F / dt^k (k = 0..3) from derivatives wrt the parameter s (Faa di Bruno via inverse-function rules)
    t1, t2, t3, t4 = T[1], T[2], T[3], T[4]
    f1, f2, f3, f4 = F[1], F[2], F[3], F[4]
    d1 = f1 / t1
    d2 = (f2 * t1 - f1 * t2) / t1**3
    d3 = (f3 * t1**2 - 3 * f2 * t1 * t2 - f1 * t1 * t3 + 3 * f1 * t2**2) / t1**5
    return [F[0], d1, d2, d3]

def point(V, s):
    g, lab = worldline(V)
    T, X, Y = lab(s)
    x = lab_derivs(T, X); y = lab_derivs(T, Y)
    r = [x[0], y[0]]; r2 = [x[2], y[2]]; r3 = [x[3], y[3]]
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1]
    a22, a33, a23 = dot(r2, r2), dot(r3, r3), dot(r2, r3)
    den = a22**mpf(1.5) + a33 - 3 * a23**2 / (4 * a22)
    q = [r[k] + 2 * a22 * r2[k] / den for k in range(2)]
    v = [x[1], y[1]]
    return T[0], r, q, v, T[1]

res = {}
for V in [mpf(0), mpf('0.01'), mpf('0.05'), mpf('0.1'), mpf('0.3')]:
    g, _ = worldline(V)
    # check H1032e: |q| at V = 0; uniform motion of q at V > 0 (q - q(0) - V t, with q(0) taken at s = 0)
    ts = [mpf(k) * 2 * pi / 16 for k in range(17)]
    pts = [point(V, s) for s in ts]
    t0, _, q0, _, _ = pts[0]
    dev = max(max(abs(p[2][0] - q0[0] - V * (p[0] - t0)), abs(p[2][1] - q0[1])) for p in pts)
    speed = max(abs(sqrt(p[3][0]**2 + p[3][1]**2) - 1) for p in pts)
    # lab-time average over one period: (1/T) int (r - q) dt = (1/T) int (r - q) t'(s) ds, T = 2 pi gamma
    avg = [quad(lambda s, k=k: (point(V, s)[1][k] - point(V, s)[2][k]) * point(V, s)[4], [0, pi, 2 * pi]) / (2 * pi * g) for k in range(2)]
    kap = avg[1] / V if V > 0 else None
    res[float(V)] = (dev, avg, kap)
    P('V/c %-5s gamma %.6f  |v_ladunku| - c max %.1e  q: max|q - q0 - V t| (y: |q_y - q0_y|) %.2e R  delta = <r - q>_t: x %+.3e, y %+.12f R'
      '  kappa = delta_y/(R V) %s' % (mp.nstr(V, 3), float(g), float(speed), float(dev), float(avg[0]), float(avg[1]),
                                       'n/d' if kap is None else '%+.9f' % float(kap)))
d0 = res[0.0]
he = d0[0] < 1e-12 and all(res[v][0] < 1e-9 for v in res)
k01 = res[0.01][2]
hk = abs(k01 + mpf(0.5)) < mpf('0.01')
hs = all(abs(res[v][1][0]) < 1e-9 for v in res)
P('H1032e (q z (28): V = 0 |q| < 1e-12, ruch jednostajny < 1e-9 R): %s' % ('TAK' if he else 'NIE'))
P('H1032k (|kappa + 1/2| < 0,01 przy V/c = 0,01): kappa = %+.9f -> %s' % (float(k01), 'TAK' if hk else 'NIE'))
P('H1032s (delta wzdluz V < 1e-9 R; wzdluz S = 0 z konstrukcji -- ruch plaski): %s' % ('TAK' if hs else 'NIE'))
open(os.path.join(D, 'out', 'ana1032.txt'), 'w').write('\n'.join(out) + '\n')
# decomposition: x_c = boosted rest-frame centre (line x = V t, y = 0); delta = (<r>_t - x_c) + (x_c - q)
P('Rozklad (V/c = 0,01): delta = (<r>_t - x_c) + (x_c - q), x_c = pchniety srodek ukladu spoczynkowego (x = V t, y = 0)')
V = mpf('0.01'); g, _ = worldline(V)
qy = point(V, mpf(0))[2][1]
ry = quad(lambda s: point(V, s)[1][1] * point(V, s)[4], [0, pi, 2 * pi]) / (2 * pi * g)
P('  <r_y>_t - x_c = %+.9f R V  (srednia ladunku po czasie lab wzgledem srodka pchnietego)' % float(ry / V))
P('  x_c - q_y     = %+.9f R V  (srodek pchniety wzgledem srodka masy Rivasa z (28))' % float(-qy / V))
P('  energia: U = -e delta.E = -e kappa S.(V x E)/(m c^2) = (-2 kappa) x U_Dirac, U_Dirac = (e/(2 m c^2)) S.(V x E) (z Thomasem, g = 2)')
P('  kappa = +3/2 -> U = -3 U_Dirac; sama srednia ladunku (bez x_c - q) dalaby (-2 <r_y>/(R V)) U_Dirac')
open(os.path.join(D, 'out', 'ana1032.txt'), 'w').write('\n'.join(out) + '\n')
# consequence for hydrogen 2P3/2 - 2P1/2 at order alpha^4 (spin-orbit only; leading Dirac interval 10 943,688 MHz, audit 870)
FS0, MEAS, SIG = mpf('10943.688'), mpf('10969.045'), mpf('0.015')
for lab, kap in (('Rivas, q z (28) (kappa = +3/2)', mpf(1.5)), ('sama srednia ladunku (kappa = +1/2)', mpf(0.5)), ('Dirac z Thomasem (kappa = -1/2)', mpf(-0.5))):
    fs = -2 * kap * FS0
    P('  2P3/2 - 2P1/2 rzedu a^4, %-36s %+.3f MHz = %+.3f ueV (%.4f mm) wobec %.3f(15) MHz (Hagley, Pipkin 1994; Lundeen, Pipkin 1981)' % (
        lab, float(fs), float(fs) * 4.135667696e-3, 299792458.0 / abs(float(fs)) * 1e-3, float(MEAS)))
open(os.path.join(D, 'out', 'ana1032.txt'), 'w').write('\n'.join(out) + '\n')
