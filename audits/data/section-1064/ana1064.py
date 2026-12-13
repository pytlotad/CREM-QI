#!/usr/bin/env python3
# Audit 1064: dynamic source of +-1/2 in k = L + sigma (spin rotation angle per cycle, Keppeler 2002).  See prereg1064.txt.
from mpmath import mp, mpf, sqrt, cos, sin, pi
from collections import Counter
import numpy as np
mp.dps = 40
AL = mpf(1) / mpf('137.035999177'); C = 1 / AL
GE = mpf('2.00231930436092'); MP = mpf('1836.15267343'); GP = mpf('5.5856946893')
HA_MHZ = mpf('6.579683920502e9'); HA_EV = mpf('27.211386245988'); CCM = mpf('2.99792458e10')
HP = mpf('10969.045')   # Hagley & Pipkin 1994, 2P3/2 - 2P1/2 (MHz), +-0.015 (repo, audits 1013 / 1030 / 1057)
out = []; P = out.append
def ES(nr, k, mu): return mu * C**2 * ((1 + AL**2 / (nr + sqrt(k**2 - AL**2))**2) ** mpf(-0.5) - 1)
# H1064k
ok = True
for n in range(1, 7):
    dirac = Counter(); rule = Counter()
    for l in range(n):
        for s in (mpf(1) / 2, -mpf(1) / 2):
            j = l + s
            if j >= mpf(1) / 2: dirac[int(j + mpf(1) / 2)] += 1
            k = l + mpf(1) / 2 + s
            if k >= 1 and n - k >= 0: rule[int(k)] += 1
    ok &= dirac == rule
    P('n %d Dirac k-multiset %s  rule %s' % (n, dict(sorted(dirac.items())), dict(sorted(rule.items()))))
P('H1064k: %s' % ('TAK' if ok else 'NIE'))
# spin rotation per radial period with the om() formula of local888 (MODE 0 fields)
GL_x, GL_w = np.polynomial.legendre.leggauss(400)
def om(qq, m, g2, u, Ex, Ey, Bz):
    b2 = (u[0]**2 + u[1]**2) / C**2; ga = 1 / sqrt(1 - b2); bxE = (u[0] * Ey - u[1] * Ex) / C
    return -(qq / (m * C)) * ((g2 / 2 - 1 + 1 / ga) * Bz - (g2 / 2 - ga / (ga + 1)) * bxE)
def rot(n, L, M1, G1, G2, M2=mpf(1)):
    MT = M1 + M2; mu = M1 * M2 / MT; a = n**2 / mu; e = sqrt(1 - (L / n)**2); nm = sqrt(1 / (mu * a**3)); se = sqrt(1 - e**2)
    s1 = s2 = mpf(0)
    for x, w in zip(GL_x, GL_w):
        E = pi * (mpf(float(x)) + 1); wt = pi * mpf(float(w))
        Ed = nm / (1 - e * cos(E)); rx, ry = a * (cos(E) - e), a * se * sin(E); vx, vy = -a * sin(E) * Ed, a * se * cos(E) * Ed
        r3 = (rx**2 + ry**2) ** mpf(1.5)
        u1 = (-(M2 / MT) * vx, -(M2 / MT) * vy); u2 = ((M1 / MT) * vx, (M1 / MT) * vy)
        Ex, Ey = rx / r3, ry / r3
        B1 = (-1 / C) * (u2[0] * (-ry) - u2[1] * (-rx)) / r3; B2 = (1 / C) * (u1[0] * ry - u1[1] * rx) / r3
        dt = wt / Ed
        s1 += om(+1, M1, G1, u1, Ex, Ey, B1) * dt; s2 += om(-1, M2, G2, u2, Ex, Ey, B2) * dt
    return s1, s2, mu
def dpi(L): return 2 * pi * (L / sqrt(L**2 - AL**2) - 1)
P('')
P('## spin rotation per radial period / Sommerfeld perihelion precession (rho), hydrogen (electron = particle 2)')
okp = okq = True
for n, L in ((2, mpf(1) / 2), (2, mpf(3) / 2), (3, mpf(3) / 2), (3, mpf(5) / 2)):
    s1, s2, mu = rot(n, L, MP, GP, GE); d = dpi(L); re, rp = s2 / d, s1 / d
    okp &= abs(re - 1) < 5e-3; okq &= abs(rp) < 0.01
    P('n %d L %s  dpi %.6e rad  electron %.6e (rho_e %.6f; (g-1) mu^2 = %.6f)  proton %.6e (rho_p %.6f)' % (n, L, d, s2, re, (GE - 1) * mu**2, s1, rp))
P('H1064p (GLOWNA P): %s' % ('TAK' if okp else 'NIE'))
P('H1064q: %s' % ('TAK' if okq else 'NIE'))
P('')
s1, s2, mu = rot(2, mpf(3) / 2, MP, GP, GE); rho = s2 / dpi(mpf(3) / 2)
def split(rh, mu):
    k1, k2 = mpf(3) / 2 + rh / 2, mpf(3) / 2 - rh / 2
    return (ES(2 - k1, k1, mu) - ES(2 - k2, k2, mu)) * HA_MHZ
for name, rh in (('rule k = L + sigma (rho 1)', mpf(1)), ('continuous k = L + sigma rho_e', rho)):
    f = split(rh, mu); P('%-32s 2P3/2 - 2P1/2 %.3f MHz = %.5f cm = %.5f ueV; vs Hagley-Pipkin 1994 %+.3e' % (name, f, CCM / (f * 1e6), f / HA_MHZ * HA_EV * 1e6, (f - HP) / HP))
f = split(rho, mu); P('H1064a: %s' % ('TAK' if abs(f - HP) / HP < 5e-4 else 'NIE'))
P('')
P('## Ps (raport): positron = particle 1 (M1 1, g_e)')
s1, s2, mu = rot(2, mpf(3) / 2, mpf(1), GE, GE); d = dpi(mpf(3) / 2)
P('n 2 L 3/2  dpi %.6e  electron %.6e (rho %.6f)  positron %.6e (rho %.6f)' % (d, s2, s2 / d, s1, s1 / d))
P('H1064d (GLOWNA D): %s' % ('TAK' if okp and okq else 'NIE'))
print('\n'.join(out))
