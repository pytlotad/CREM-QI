#!/usr/bin/env python3
# Audit 1003: free-free Gaunt factor from dipole matrix elements of Coulomb continuum waves.
#   g = (sqrt3/k_i) sum_l [ (l+1) |R(l->l+1)|^2 + l |R(l->l-1)|^2 ],  R(l->l') = int u_f^{l'} u_i^{l} r^-2 dr (acceleration form),
#   u_i unit amplitude at infinity, u_f energy-normalised (amplitude sqrt(2/(pi k_f))).  Atomic units, Z = 1, mu = 1.
# Waves: (a) exact (Numerov in r = x^2), (b) EBK: uniform Airy with Langer, u = C (zeta/Q)^(1/4) Ai(-zeta).  Engine untouched.
import math, time, sys
import numpy as np
from scipy.special import airy

src = open('../section-1000/p1000.py').read().split('print("== H1000t')[0]
exec(src)                                    # g_exact (van Hoof eqs. 8-10)

def numerov_waves(E, x, L):
    """w(x) for l = 0..L, u(r) = sqrt(x) w, r = x^2; unnormalised; returns array (N, L+1)."""
    N = x.size; h = x[1] - x[0]
    ls = np.arange(L + 1); c = (2 * ls + 1) ** 2 - 0.25; p = 2 * ls + 1.5
    rt = np.where(E > 0, (-2 + np.sqrt(4 + 8 * E * (ls + 0.5) ** 2)) / (4 * E), 1.0)
    xt = np.sqrt(rt)
    xs = np.maximum(xt * np.exp(-60.0 / p), x[1])
    s = np.maximum(1, np.searchsorted(x, xs))
    w = np.zeros((N, L + 1))
    tiny = 1e-30
    idx = np.arange(L + 1)
    w[s, idx] = tiny; w[np.minimum(s + 1, N - 1), idx] = tiny * (x[np.minimum(s + 1, N - 1)] / x[s]) ** p
    h12 = h * h / 12.0
    Fprev = c / x[1] ** 2 - 8 - 8 * E * x[1] ** 2
    for n in range(1, N - 1):
        Fn = c / x[n] ** 2 - 8 - 8 * E * x[n] ** 2
        Fp = c / x[n + 1] ** 2 - 8 - 8 * E * x[n + 1] ** 2
        if n > 1: Fprev = c / x[n - 1] ** 2 - 8 - 8 * E * x[n - 1] ** 2
        new = (2 * (1 + 5 * h12 * Fn) * w[n] - (1 - h12 * Fprev) * w[n - 1]) / (1 - h12 * Fp)
        w[n + 1] = np.where(n + 1 > s + 1, new, w[n + 1])
    return w

def normalise_numerov(w, x, E, amp):
    """Scale columns so that u has asymptotic amplitude amp (WKB matching at the last points)."""
    k = math.sqrt(2 * E); L = w.shape[1] - 1; ls = np.arange(L + 1)
    j = x.size - 3; h = x[1] - x[0]
    xj = x[j]; r = xj * xj
    wj = w[j]; wd = (w[j + 1] - w[j - 1]) / (2 * h)
    u = math.sqrt(xj) * wj
    du = (wj / (2 * math.sqrt(xj)) + math.sqrt(xj) * wd) / (2 * xj)
    kl = np.sqrt(2 * E + 2 / r - ls * (ls + 1) / r ** 2)
    A = np.sqrt((kl / k) * (u ** 2 + (du / kl) ** 2))
    return w * (amp / A)

def ebk_waves(E, x, L, Cnorm):
    """EBK uniform-Airy waves u(r) = C (zeta/Q)^(1/4) Ai(-zeta), returned as w = u / sqrt(x)."""
    r = x * x; N = x.size
    w = np.zeros((N, L + 1)); a = 2 * E
    for l in range(L + 1):
        Lg = l + 0.5
        r1 = (-2 + math.sqrt(4 + 8 * E * Lg * Lg)) / (4 * E)
        Q = a + 2 / np.maximum(r, 1e-300) - Lg * Lg / np.maximum(r, 1e-300) ** 2
        D = math.sqrt(4 + 8 * E * Lg * Lg)
        def Iout(rr):
            R = np.maximum(a * rr * rr + 2 * rr - Lg * Lg, 0.0)
            arg = np.clip((2 * rr - 2 * Lg * Lg) / (rr * D), -1, 1)
            return np.sqrt(R) + (1 / math.sqrt(a)) * np.log(2 * np.sqrt(a * R) + 2 * a * rr + 2) - Lg * np.arcsin(arg)
        zeta = np.zeros(N)
        out = r > r1
        S = Iout(r[out]) - Iout(np.array([r1]))[0]
        zeta[out] = (1.5 * np.maximum(S, 0)) ** (2.0 / 3.0)
        inn = (r < r1) & (r > 0)
        if inn.any():
            tmax = math.sqrt(r1 - r[inn].min())
            t = np.linspace(0, tmax, 20001)
            rr = r1 - t * t
            integrand = np.sqrt(np.maximum(-(a + 2 / rr - Lg * Lg / rr ** 2), 0)) * 2 * t
            cum = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(t))])
            T = np.interp(np.sqrt(r1 - r[inn]), t, cum)
            zeta[inn] = -(1.5 * T) ** (2.0 / 3.0)
        Qp = -2 / r1 ** 2 + 2 * Lg * Lg / r1 ** 3
        ratio = np.where(np.abs(Q) > 1e-10 * abs(Qp) * r1, zeta / np.where(Q == 0, 1, Q), Qp ** (-2.0 / 3.0))
        ratio = np.where(ratio > 0, ratio, Qp ** (-2.0 / 3.0))
        ai = airy(-zeta)[0]
        u = Cnorm * ratio ** 0.25 * ai
        u[r == 0] = 0.0
        w[:, l] = u / np.sqrt(np.maximum(x, 1e-300))
        w[x == 0, l] = 0.0
    return w

def gaunt(eps_i, frac, kind):
    Ki = eps_i / 2; Eph = frac * Ki; Kf = Ki - Eph
    ki = math.sqrt(2 * Ki); kf = math.sqrt(2 * Kf); dk = ki - kf
    Rmax = 200.0 / dk; X = math.sqrt(Rmax)
    rate = max(2 * ki * X, 2 * math.sqrt(8.0))
    h = 0.1 / rate; N = int(X / h) + 1
    x = np.linspace(0, X, N)
    om = Eph; v = ki
    L = int(4 * ki * v / om + 60)
    if kind == 'numerov':
        wi = normalise_numerov(numerov_waves(Ki, x, L + 1), x, Ki, 1.0)
        wf = normalise_numerov(numerov_waves(Kf, x, L + 1), x, Kf, math.sqrt(2 / (math.pi * kf)))
    else:
        wi = ebk_waves(Ki, x, L + 1, math.sqrt(math.pi * ki))
        wf = ebk_waves(Kf, x, L + 1, math.sqrt(2.0))
    inv = np.zeros_like(x); inv[1:] = 1 / x[1:] ** 2
    terms = np.zeros(L + 1)
    for l in range(L + 1):
        up = 2 * np.trapezoid(wf[:, l + 1] * wi[:, l] * inv, x)
        dn = 2 * np.trapezoid(wf[:, l - 1] * wi[:, l] * inv, x) if l >= 1 else 0.0
        terms[l] = (l + 1) * up * up + l * dn * dn
    tot = terms.sum()
    conv = bool(np.all(terms[-5:] < 1e-7 * tot))
    return math.sqrt(3) / ki * tot, L, N, conv

F0_1001 = {(1e-2, 0.1): 1.30489, (1e-2, 0.5): 1.11372, (1e-2, 0.9): 1.07790, (1.0, 0.1): 1.96029, (1.0, 0.5): 1.44865,
           (1.0, 0.9): 1.32395, (1e2, 0.1): 3.03049, (1e2, 0.5): 2.25067, (1e2, 0.9): 2.00207}
Ry_eV = 13.605693122994; hc = 1239.84198
t0 = time.time()
print(" eps_i   E/K   E [eV]      E [MHz]      lambda [nm]  g_exact   g_Numerov  g_EBK     g_F0(1001)  Num/ex   EBK/ex   F0/ex   L    N      conv")
q_ok = 0; b_ok = 0; c_ok = 0
for ei in (1e-2, 1.0, 1e2):
    for fr in (0.1, 0.5, 0.9):
        ge = g_exact(ei, ei * fr).real
        gn, L, N, cn = gaunt(ei, fr, 'numerov')
        gw, _, _, cw = gaunt(ei, fr, 'ebk')
        gF = F0_1001[(ei, fr)]
        EeV = ei * fr * Ry_eV
        print(f" {ei:6.0e}  {fr:3.1f}  {EeV:10.4e}  {EeV/4.135667696e-15/1e6:11.5e}  {hc/EeV:11.5e}  {ge:8.5f}  {gn:8.5f}  {gw:8.5f}  {gF:8.5f}"
              f"    {gn/ge:6.4f}  {gw/ge:6.4f}  {gF/ge:6.4f}  {L:3d}  {N:6d}  {cn and cw}   [{time.time()-t0:.0f} s]", flush=True)
        q_ok += abs(gn / ge - 1) <= 2e-3
        if ei == 1e2: b_ok += abs(gw / ge - 1) <= 0.10
        else: c_ok += abs(gw / ge - 1) <= 0.10
print(f"H1003q: {q_ok}/9 -> {'TAK' if q_ok == 9 else 'NIE'}")
print(f"H1003b (GLOWNA): {b_ok}/3 -> {'TAK' if b_ok == 3 else 'NIE'}")
print(f"H1003c: {c_ok}/6 -> {'TAK' if c_ok == 6 else 'NIE'}")
