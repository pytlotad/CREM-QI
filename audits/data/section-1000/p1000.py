#!/usr/bin/env python3
# Audit 1000: free-free photon of an unbound pair under the engine rule (photon hbar omega(r), omega(r) = sqrt(k/(mu r^3)),
# hazard P_E1/(hbar omega); hbar omega > E_kin -> capture).  Atomic units, Z = 1, infinitely heavy nucleus.
# eps_i = K/Ry, w = E/Ry (Ry = 1/2 hartree).  Engine untouched.
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 60

def g_exact(eps_i, w, trailing_I0=True):
    """Non-relativistic free-free Gaunt factor, van Hoof et al. (2014) eqs. 8-10 (after Karzas & Latter 1961 eq. 16)."""
    ei = mp.mpf(eps_i); ww = mp.mpf(w)
    hi = 1 / mp.sqrt(ei); hf = 1 / mp.sqrt(ei + ww)
    ki = 1 / hi; kf = 1 / hf
    x = -4 * ki * kf / (ki - kf) ** 2
    beta = (hi + hf) / (hi - hf)
    I = []
    for l in (0, 1):
        pref = mp.mpf(1) / 4 * (-x) ** (l + 1) * mp.exp(mp.pi * abs(hi - hf) / 2) \
            * abs(mp.gamma(l + 1 + 1j * hi) * mp.gamma(l + 1 + 1j * hf)) / mp.gamma(2 * l + 2)
        G = mp.power(abs(beta), -1j * hi - 1j * hf) * mp.hyp2f1(l + 1 - 1j * hf, l + 1 - 1j * hi, 2 * l + 2, x)
        I.append(pref * G)
    br = (hi ** 2 + hf ** 2 + 2 * hi ** 2 * hf ** 2) * I[0] - 2 * hi * hf * mp.sqrt(1 + hi ** 2) * mp.sqrt(1 + hf ** 2) * I[1]
    g = 2 * mp.sqrt(3) / (mp.pi * hi * hf) * br * (I[0] if trailing_I0 else 1)
    return complex(g)

def g_model(eps_i, w):
    return math.sqrt(2.0 / 3.0) * math.sqrt(1.0 + (eps_i / 2.0) * (w / 2.0) ** (-2.0 / 3.0))

print("== H1000t: van Hoof table 2 check values (orientation: Born for eps_i >> w, classical for eps_i << 1)")
checks = [(1e-8, 1e-8, 1.0011), (1e-8, 1.0, 1.1040), (1.0, 1e-8, 10.550), (10.0, 1.0, 0.97004)]
for trailing in (True, False):
    ok = 0; rows = []
    for ei, w, ref in checks:
        g = g_exact(ei, w, trailing)
        ok += abs(g.real / ref - 1) <= 1e-3
        rows.append(f"   eps_i {ei:.0e} w {w:.0e}: g = {g.real:.6f} (Im {g.imag:+.1e}) ref {ref}")
    print(f" form with trailing I_0 = {trailing}: {ok}/4")
    print("\n".join(rows))
    if trailing: ok_trailing = ok
print(f"H1000t: {'TAK' if ok_trailing == 4 else 'NIE'} (form as printed, trailing I_0)")

print("\n== Report grid: g_exact, g_model, ratio (H and Ps identical in reduced-mass Rydberg units)")
Ry_eV = 13.605693122994
hc_eVnm = 1239.84198
print(" eps_i     E/K     w          E [eV]       E [MHz]        lambda [nm]     g_exact    g_model   ratio")
ratios_classical = []
for ei in (1e-4, 1e-2, 1.0, 1e2):
    for f in (0.01, 0.1, 0.5, 0.9, 0.99):
        w = ei * f
        ge = g_exact(ei, w).real; gm = g_model(ei, w)
        EeV = w * Ry_eV; EMHz = EeV / 4.135667696e-15 / 1e6
        print(f" {ei:7.0e}  {f:5.2f}  {w:9.2e}  {EeV:11.4e}  {EMHz:13.5e}  {hc_eVnm/EeV:13.5e}  {ge:9.5f}  {gm:8.5f}  {gm/ge:7.4f}")
        if ei <= 1e-2 and w <= 1e-2: ratios_classical.append(gm / ge)
okg = all(abs(r - 1) <= 0.10 for r in ratios_classical)
print(f"H1000g: classical corner ratios {min(ratios_classical):.4f} - {max(ratios_classical):.4f} -> {'TAK' if okg else 'NIE'}")

print("\n== H1000n / H1000e: Coulomb hyperbolae, eps_i = 1 (K = 0.5 Ha, v = 1), engine hazard binned in E")
K = 0.5; v = math.sqrt(2 * K)
Emin = 0.05 * K; rE = Emin ** (-2.0 / 3.0)
bmax2 = rE ** 2 * (2 * K + 2 / rE) / v ** 2
Nb = 2000
b = np.sqrt((np.arange(Nb) + 0.5) / Nb * bmax2); wb = math.pi * bmax2 / Nb
R0 = 200.0
L = b * v
v0 = math.sqrt(2 * K + 2 / R0)
pos = np.stack([-np.sqrt(R0 ** 2 - b ** 2), b], axis=1)
rhat = pos / R0; that = np.stack([-rhat[:, 1], rhat[:, 0]], axis=1)
vt = L / R0; vr = -np.sqrt(v0 ** 2 - vt ** 2)
vel = rhat * vr[:, None] + that * vt[:, None]
# sign of tangential so that r x v = +L
cz = pos[:, 0] * vel[:, 1] - pos[:, 1] * vel[:, 0]
vel = np.where((cz < 0)[:, None], rhat * vr[:, None] - that * vt[:, None], vel)
edges = np.linspace(Emin, K, 21)
Ndyn = np.zeros(20); Ncap = 0.0; Emax_ff = 0.0
h = 0.004
def f(p, q):
    r = np.linalg.norm(p, axis=1)
    return q, -p / r[:, None] ** 3
active = np.ones(Nb, bool); steps = 0
while active.any() and steps < 400000:
    p = pos[active]; q = vel[active]
    r = np.linalg.norm(p, axis=1); dt = (h * r ** 1.5)[:, None]
    k1p, k1v = f(p, q)
    k2p, k2v = f(p + 0.5 * dt * k1p, q + 0.5 * dt * k1v)
    k3p, k3v = f(p + 0.5 * dt * k2p, q + 0.5 * dt * k2v)
    k4p, k4v = f(p + dt * k3p, q + dt * k3v)
    pn = p + dt / 6 * (k1p + 2 * k2p + 2 * k3p + k4p); qn = q + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
    rm = np.linalg.norm(0.5 * (p + pn), axis=1)
    E = rm ** -1.5
    rate = (2.0 / 3.0) * rm ** -4 / E          # P/(hbar omega), alpha^3 dropped (common factor)
    wgt = rate * dt[:, 0] * wb
    ff = E <= K
    idx = np.searchsorted(edges, E[ff]) - 1
    m = (idx >= 0) & (idx < 20)
    np.add.at(Ndyn, idx[m], wgt[ff][m])
    Ncap += wgt[~ff].sum()
    if ff.any(): Emax_ff = max(Emax_ff, E[ff].max())
    pos[active] = pn; vel[active] = qn
    rn = np.linalg.norm(pn, axis=1); out = (rn > R0) & (np.sum(pn * qn, axis=1) > 0)
    ai = np.where(active)[0]; active[ai[out]] = False
    steps += 1
def dsig(E):
    r = E ** (-2.0 / 3.0)
    return (2.0 / 3.0) * r ** -2.5 * 4 * math.pi * r ** 2 * math.sqrt(2 * K + 2 / r) / v ** 2 * (2.0 / 3.0) * E ** (-5.0 / 3.0)
Ncl = np.array([sum(dsig(edges[i] + (j + 0.5) * (edges[i + 1] - edges[i]) / 400) for j in range(400)) * (edges[i + 1] - edges[i]) / 400
                for i in range(20)])
dev = Ndyn / Ncl - 1
print(f" steps {steps}, trajectories finished {Nb - active.sum()}/{Nb}")
for i in range(20):
    print(f"  E/K {edges[i]/K:.3f}-{edges[i+1]/K:.3f}: N_dyn/N_closed - 1 = {dev[i]:+.2e}")
okn = np.all(np.abs(dev) <= 1e-2) and Emax_ff <= K
print(f"H1000n: max |dev| {np.abs(dev).max():.2e}, E_max(ff)/K {Emax_ff/K:.6f} -> {'TAK' if okn else 'NIE'}")
last = dsig(K * (1 - 1e-9))
print(f"H1000e: E_max(ff)/K - 1 = {Emax_ff/K - 1:+.2e}; dsigma/dE at E -> K: {last:.4e} (finite, > 0); above K: capture only "
      f"(hazard weight to capture {Ncap:.4e} vs free-free {Ndyn.sum():.4e} in E >= 0.05 K) -> "
      f"{'TAK' if abs(Emax_ff/K - 1) <= 1e-3 and last > 0 else 'NIE'}")
