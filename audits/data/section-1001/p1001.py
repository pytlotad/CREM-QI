#!/usr/bin/env python3
# Audit 1001: free-free photon from the Fourier spectrum of the Coulomb passage (classical Gaunt factor G(nu), Macdonald functions),
# with the photon-energy edge from the balance (E <= K).  Rules F0 (initial hyperbola) and FM (mid-step energy K - E/2).
# Atomic units, Z = 1, infinitely heavy nucleus; eps_i = K/Ry, w = E/Ry (Ry = 1/2 hartree).  Engine untouched.
import math, time
import numpy as np
import mpmath as mp

src = open('../section-1000/p1000.py').read().split('print("== H1000t')[0]
exec(src)                      # g_exact (van Hoof eqs. 8-10) and g_model (1000 local-omega rule)
mp.mp.dps = 40

def Kpair(nu, x):
    p = 1j * mp.mpf(nu)
    K = mp.besselk(p, x)
    Kd = -(mp.besselk(p - 1, x) + mp.besselk(p + 1, x)) / 2
    return mp.re(K), mp.re(Kd)

def G(nu):
    nu = mp.mpf(nu)
    def f(e):
        K, Kd = Kpair(nu, nu * e)
        return e * (Kd ** 2 + (1 - 1 / e ** 2) * K ** 2)
    pts = [1, 1.5, 3, 10]
    s = 1 / nu
    for c in (0.3 * s, s, 3 * s, 10 * s, 30 * s):
        if c > pts[-1]: pts.append(c)
    pts.append(mp.inf)
    I = mp.quad(f, pts)
    return float(mp.sqrt(3) / mp.pi * nu ** 2 * mp.exp(mp.pi * nu) * I)

t0 = time.time()
print("== H1001n: Macdonald form vs direct quadrature of a_omega over xi (v = 1: a = T = 1, omega = nu)")
okn = 0
for nu in (0.1, 1.0):
    for e in (1.5, 5.0):
        K, Kd = Kpair(nu, nu * e)
        form = float(4 * nu ** 2 * mp.exp(mp.pi * nu) * (Kd ** 2 + (1 - 1 / e ** 2) * K ** 2))
        xc = 12.0; N = int(2 * xc * nu * e * math.cosh(xc) / 0.2) + 1; dxi = 2 * xc / (N - 1)
        acc = np.zeros(2, complex); chunk = 2_000_000
        xs_all = np.linspace(-xc, xc, N)
        for i0 in range(0, N, chunk):
            xi = xs_all[i0:i0 + chunk]
            ch = np.cosh(xi); sh = np.sinh(xi)
            x = e - ch; y = math.sqrt(e * e - 1) * sh; r = e * ch - 1
            t = e * sh - xi
            wgt = np.full(xi.size, dxi);
            if i0 == 0: wgt[0] *= 0.5
            if i0 + chunk >= N: wgt[-1] *= 0.5
            ph = np.exp(1j * nu * t) * r * wgt / r ** 3
            acc += np.array([np.sum(-x * ph), np.sum(-y * ph)])
        num = float(np.sum(np.abs(acc) ** 2))
        ok = abs(num / form - 1) <= 1e-4; okn += ok
        print(f" nu {nu:4.1f} e {e:3.1f}: |a_w|^2 form {form:.8e} quad {num:.8e} rel {num/form-1:+.2e} ({N} pts) {'TAK' if ok else 'NIE'}")
print(f"H1001n: {okn}/4 -> {'TAK' if okn == 4 else 'NIE'}   [{time.time()-t0:.0f} s]")

print("\n== H1001k: G(nu) vs g_exact(eps_i = 1e-8, w = 2 nu eps_i^1.5)")
okk = 0
for nu in (0.01, 0.1, 1.0, 10.0, 100.0):
    gF = G(nu); ge = g_exact(1e-8, 2 * nu * 1e-12).real
    ok = abs(gF / ge - 1) <= 2e-3; okk += ok
    print(f" nu {nu:7.2f}: G = {gF:.6f}  g_exact = {ge:.6f}  rel {gF/ge-1:+.2e} {'TAK' if ok else 'NIE'}")
print(f"H1001k: {okk}/5 -> {'TAK' if okk == 5 else 'NIE'}   [{time.time()-t0:.0f} s]")

print("\n== Grid (H1001c, H1001b, H1001e): H and Ps identical in reduced-mass Rydberg units; spin does not enter")
Ry_eV = 13.605693122994; hc = 1239.84198
print(" eps_i    E/K   E [eV]      E [MHz]      lambda [nm]   g_exact   g_1000   g_F0     g_FM     F0/ex   FM/ex   1000/ex")
cls = []; born_F0 = []; born_FM = []; tip = []
for ei in (1e-4, 1e-2, 1.0, 1e2):
    for fr in (0.01, 0.1, 0.5, 0.9, 0.99):
        w = ei * fr
        ge = g_exact(ei, w).real; gm = g_model(ei, w)
        vi = math.sqrt(ei); om = w / 2
        gF0 = G(om / vi ** 3)
        Km = ei / 2 - om / 2; vm = math.sqrt(2 * Km)
        gFM = (vi ** 2 / vm ** 2) * G(om / vm ** 3)
        EeV = w * Ry_eV
        print(f" {ei:6.0e}  {fr:4.2f}  {EeV:10.4e}  {EeV/4.135667696e-15/1e6:11.5e}  {hc/EeV:11.5e}  {ge:8.5f} {gm:8.5f} {gF0:8.5f} {gFM:8.5f}"
              f"  {gF0/ge:6.4f}  {gFM/ge:6.4f}  {gm/ge:6.4f}")
        if ei <= 1e-2: cls.append(gF0 / ge)
        if ei == 1e2: born_F0.append(gF0 / ge); born_FM.append(gFM / ge)
        if fr == 0.99: tip.append((gF0, gFM))
c_ok = sum(abs(r - 1) <= 0.10 for r in cls)
print(f"H1001c (GLOWNA): {c_ok}/10, F0/exact {min(cls):.4f} - {max(cls):.4f} -> {'TAK' if c_ok == 10 else 'NIE'}")
b0 = sum(abs(r - 1) <= 0.10 for r in born_F0); bm = sum(abs(r - 1) <= 0.10 for r in born_FM)
print(f"H1001b: F0 {b0}/5 ({min(born_F0):.3f} - {max(born_F0):.3f}) -> {'TAK' if b0 == 5 else 'NIE'};"
      f" FM {bm}/5 ({min(born_FM):.3f} - {max(born_FM):.3f}) -> {'TAK' if bm == 5 else 'NIE'}")
e_ok = all(a > 0 and b > 0 and math.isfinite(a) and math.isfinite(b) for a, b in tip)
print(f"H1001e: tip E/K = 0.99 values finite and > 0 in 4/4 eps_i -> {'TAK' if e_ok else 'NIE'}   [{time.time()-t0:.0f} s]")
