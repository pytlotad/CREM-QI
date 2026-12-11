#!/usr/bin/env python3
# Audit 998: hbar threshold for a photon outside a bound state -- offline cyclotron prototype (single electron in uniform B).
# Q1 (H998d): relativistic Boris gyration -> canonical action and omega = dE/dJ.
# Q2 (H998a, H998i): photon energy variants A / IU / IL vs Brown-Gabrielse cyclotron lines, m_s = -1/2 and +1/2 separately.
# Q3 (report): Larmor hazard on EBK orbit, sharp vs Exp(1) threshold, free-space lifetime, IU cascade drift.
import math
from decimal import Decimal as D, getcontext
import numpy as np

getcontext().prec = 50

print("== Q1 / H998d: Boris, m = c = q = B = 1, B along z, guiding centre at origin")
ok_d = True
for x in (0.01, 0.5, 2.0):
    p0 = math.sqrt(x); J0 = x / 2; g = math.sqrt(1 + x)
    nper = 200000; dt = 2 * math.pi * g / nper; K = 3
    pos = np.array([p0, 0.0]); u = np.array([0.0, -p0])           # clockwise for q > 0, r = p/B
    pos = pos - 0.5 * dt * u / g                                    # leapfrog: position at t = -dt/2
    act = 0.0; ang = 0.0; phi_prev = math.atan2(u[1], u[0])
    for _ in range(K * nper):
        t = 0.5 * dt / g                                            # Boris rotation, B = z, q = m = 1 (gamma constant)
        up = np.array([u[0] + u[1] * t, u[1] - u[0] * t])
        s = 2 * t / (1 + t * t)
        u = np.array([u[0] + up[1] * s, u[1] - up[0] * s])
        newpos = pos + dt * u / g
        mid = 0.5 * (pos + newpos); A = 0.5 * np.array([-mid[1], mid[0]])
        act += float(np.dot(u + A, newpos - pos))
        pos = newpos
        phi = math.atan2(u[1], u[0]); d = phi - phi_prev
        d = (d + math.pi) % (2 * math.pi) - math.pi; ang += d; phi_prev = phi
    Jn = act / abs(ang); om = abs(ang) / (K * nper * dt)
    eJ = Jn / J0 - 1; eW = om * g - 1                               # dE/dJ = 1/E = 1/g
    ok = abs(eJ) <= 1e-6 and abs(eW) <= 1e-6; ok_d &= ok
    print(f"x = {x:5.2f}  J_num/(p^2/2) - 1 = {eJ:+.2e}   omega_num/(dE/dJ) - 1 = {eW:+.2e}   {'TAK' if ok else 'NIE'}")
print(f"H998d: {'TAK' if ok_d else 'NIE'}")

print("\n== Q2 / H998a, H998i: lines n_up -> n_up - 1 (Decimal 50 digits)")
h = D("4.135667696e-15")          # eV s (exact SI)
mc2 = D("510998.95000")           # eV (CODATA 2018)
c = D("299792458")
nuc = D("149.0e9")                # Hz, nominal (order of Hanneke 2011 trap)
hnu = h * nuc
dl = nuc * hnu / mc2              # delta in Hz
def E(J):                         # J in units of hbar (J_tot)
    return mc2 * (1 + 2 * J * hnu / mc2).sqrt()
ok_a = 0; ok_i = 0
print(" m_s   n_up   (A/h-BG)/delta   (IU/h-BG)/delta   (IL/h-BG)/delta   A/h - nu_c [Hz]")
for ms in (D("-0.5"), D("0.5")):
    for n in range(1, 5):
        Ju = D(n) + D("0.5") + ms; Jl = Ju - 1
        A = (E(Ju) - E(Jl)) / h; IU = hnu * mc2 / E(Ju) / h; IL = hnu * mc2 / E(Jl) / h
        BG = nuc - dl * (D(n) + ms)
        ra = (A - BG) / dl; ru = (IU - BG) / dl; rl = (IL - BG) / dl
        ok_a += abs(ra) <= D("0.01"); ok_i += (D("-0.51") <= ru <= D("-0.49")) and (D("0.49") <= rl <= D("0.51"))
        print(f" {float(ms):+.1f}   {n}      {float(ra):+.3e}       {float(ru):+.6f}         {float(rl):+.6f}        {float(A - nuc):+.3f}")
print(f"H998a (GLOWNA): {ok_a}/8 -> {'TAK' if ok_a == 8 else 'NIE'}")
print(f"H998i: {ok_i}/8 -> {'TAK' if ok_i == 8 else 'NIE'}")

print("\n== Q3 report")
dlf = float(dl); hnuf = float(hnu)
print(f"(r1) nu_c = 149,0 GHz = {float(c/nuc)*1e9:.4e} nm = {hnuf:.6e} eV ({hnuf*1e6:.3f} ueV)")
print(f"     delta = {dlf:.3f} Hz = {float(c)/dlf*1e9:.4e} nm = {float(h)*dlf:.4e} eV ({float(h)*dlf*1e6:.4e} ueV); delta/nu_c = {dlf/float(nuc):.4e}")
print(f"     delta/2 = {dlf/2:.3f} Hz = {float(h)*dlf/2*1e6:.4e} ueV")
print("(r2) Larmor hazard on EBK orbit J_orb = (n+1/2) hbar vs n gamma_c: ratio (n+1/2)/n; with floor 1/2 hbar: 1")
for n in range(0, 5):
    print(f"     n = {n}: hazard/gamma_c = {n+0.5:.1f} (no floor), {n:.1f} (floor)   QM n = {n}")
e = 1.602176634e-19; eps0 = 8.8541878128e-12; me = 9.1093837015e-31; cc = 299792458.0
wc = 2 * math.pi * 149.0e9
gc = e**2 * wc**2 / (3 * math.pi * eps0 * me * cc**3)
print(f"(r4) gamma_c (free space, 149,0 GHz) = {gc:.4f} 1/s, 1/gamma_c = {1/gc:.4f} s;  13 s / 140 = {13/140:.4f} s (Peil, Gabrielse 1999)")
rng = np.random.default_rng(998); N = 100000
for name, thr in (("sharp threshold", np.ones(N)), ("Exp(1) threshold", rng.exponential(1.0, N))):
    tw = thr / gc
    print(f"(r3) n = 1 -> 0, {name:17s}: mean dwell {tw.mean():.4f} s, CV {tw.std()/tw.mean():.4f}")
J = D(4) + D("0.5") + D("-0.5")   # m_s = -1/2, n = 4 -> J_tot = 4
Ecur = E(J)
for k in range(4):
    Ecur = Ecur - hnu * mc2 / Ecur
    Jn = (Ecur * Ecur - mc2 * mc2) / (2 * mc2 * hnu)
    print(f"(r5) IU cascade m_s = -1/2, after photon {k+1}: J_tot - lattice = {float(Jn - (J - k - 1)):+.4e} hbar")
