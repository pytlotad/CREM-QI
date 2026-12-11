#!/usr/bin/env python3
# Audit 1006: radiative capture / photoionisation (n <= 4, all l) from EBK waves (continuum: uniform Airy + Langer, 1003;
# bound: EBK wave of 733-734) vs exact (u_qm x Numerov continuum); the engine's mode rule 579 for comparison.
# Atomic units, mu = 1, Z = 1, infinitely heavy nucleus.  Engine untouched.
import math, time
import numpy as np

s733 = open('../section-733/ana733.py').read().split('\ndef radial(')[0]
exec(s733)                                       # u_qm, u_ebk2, hermite_fn, ALPHA
s1003 = open('../section-1003/p1003.py').read().split('F0_1001 =')[0]
s1003 = s1003.replace("open('../section-1000/p1000.py')", "open('../section-1000/p1000.py')")
exec(s1003)                                      # numerov_waves, normalise_numerov, ebk_waves
alpha = 1 / 137.035999177
HA_eV = 27.211386245988; hc = 1239.84198; h_eVs = 4.135667696e-15

def continuum(K, lmax):
    k = math.sqrt(2 * K)
    R = max(400.0 / k ** 2, 3000.0); X = math.sqrt(R)
    h = 0.1 / max(2 * k * X, 2 * math.sqrt(8.0)); N = int(X / h) + 1
    x = np.linspace(0, X, N)
    wq = normalise_numerov(numerov_waves(K, x, lmax), x, K, math.sqrt(2 / (math.pi * k)))
    we = ebk_waves(K, x, lmax, math.sqrt(2.0))
    return x, wq, we

def sigma_pi_1s_analytic(K):
    I = 0.5; om = K + I; e = math.sqrt(om / I - 1)
    return (2 ** 9 * math.pi ** 2 * alpha / 3) * (I / om) ** 4 * math.exp(4 - 4 * math.atan(e) / e) / (1 - math.exp(-2 * math.pi / e))

def rule579(K, n, lp, lin_max=8):
    """sigma (a0^2) of capture into (n, lp) by the engine's midpoint mode rule (crem_interactions.cpp captureModeRuleChannels)."""
    k = math.sqrt(2 * K); tot = 0.0
    nodes = 200001; span = 20.0
    for lin in range(0, lin_max + 1):
        if lp not in (lin - 1, lin + 1) or lp < 0: continue
        lg = max(lin, lp)
        ah = 1 / (2 * K); ecc = math.sqrt(1 + 2 * K * lg * lg); T = math.sqrt(ah ** 3)
        F = np.linspace(-span, span, nodes); dF = F[1] - F[0]
        xx = ah * (ecc - np.cosh(F)); yy = ah * math.sqrt(ecc * ecc - 1) * np.sinh(F)
        r = np.sqrt(xx * xx + yy * yy); r3 = r ** 3
        t = T * (ecc * np.sinh(F) - F); ax = -xx / r3; ay = -yy / r3
        w = T * (ecc * np.cosh(F) - 1) * dF; w[0] *= 0.5; w[-1] *= 0.5
        sign = 1.0 if lp == lin - 1 else -1.0
        om = K + 0.5 / n ** 2
        ph = -om * t; cs = np.cos(ph); sn = np.sin(ph)
        re = np.sum(w * (ax * cs - sign * ay * sn)); im = np.sum(w * (ax * sn + sign * ay * cs))
        dEdw = (2 * alpha ** 3 / (3 * math.pi)) * (re * re + im * im) / 2
        P = (2 * lg / (2 * lin + 1)) * dEdw / om / n ** 3
        tot += (math.pi / k ** 2) * (2 * lin + 1) * P
    return tot

t0 = time.time()
chan = [(n, l) for n in range(1, 5) for l in range(n)]
okq = 0; okw = 0; okt = 0
for KB in (0.01, 0.1, 1.0):
    K = 0.5 * KB; k = math.sqrt(2 * K)
    x, wq, we = continuum(K, 5)
    r = x * x; sel = (r > 0) & (r <= 3.0 * 16 + 60)
    xs = x[sel]; rs = r[sel]
    print(f"\n== K/B = {KB}  (K = {K*HA_eV:.4f} eV)   [{time.time()-t0:.0f} s]")
    print(" nl   omega [eV]   omega [MHz]   lambda [nm]   sigma_PI exact [a0^2]  EBK/ex   | sigma_rec exact [a0^2]  EBK/ex   579/ex")
    totq = tote = tot579 = 0.0
    for n, l in chan:
        uq = u_qm(n, l, rs)
        ue, _ = u_ebk2(n, l, rs)
        if np.trapezoid(ue * uq, rs) < 0: ue = -ue
        om = K + 0.5 / n ** 2
        sq = se = 0.0; recw = 0.0
        for lp in (l - 1, l + 1):
            if lp < 0: continue
            cq = np.sqrt(xs) * wq[sel, lp]; ce = np.sqrt(xs) * we[sel, lp]
            Rq = np.trapezoid(cq * uq * rs * 2 * xs, xs); Re = np.trapezoid(ce * ue * rs * 2 * xs, xs)
            sq += max(l, lp) * Rq * Rq; se += max(l, lp) * Re * Re
        pre = 4 * math.pi ** 2 * alpha * om / 3 / (2 * l + 1)
        spq = pre * sq; spe = pre * se
        mil = 2 * (2 * l + 1) * alpha ** 2 * om ** 2 / k ** 2
        rq = mil * spq; re_ = mil * spe; r579 = rule579(K, n, l)
        totq += rq; tote += re_; tot579 += r579
        okw += abs(spe / spq - 1) <= 0.10
        eV = om * HA_eV
        print(f" {n}{'spdf'[l]}  {eV:10.5f}  {eV/h_eVs/1e6:12.5e}  {hc/eV:10.4f}   {spq:12.5e}            {spe/spq:6.4f}   | {rq:12.5e}            {re_/rq:6.4f}   {r579/rq:6.4f}", flush=True)
        if (n, l) == (1, 0):
            an = sigma_pi_1s_analytic(K); okq += abs(spq / an - 1) <= 2e-3
            print(f"      1s analytic(prereg) {an:.6e}  exact-numeric/analytic {spq/an:.6f}   EBK/analytic {spe/an:.6f};  POST HOC with exp(-4 atan(e)/e): exact {spq/an*math.e**4:.6f}  EBK {spe/an*math.e**4:.6f}")
    okt += abs(tote / totq - 1) <= 0.05
    print(f" total n<=4: sigma_rec exact {totq:.5e} a0^2 = {totq*0.28002852e-16*1e24:.4f} b; EBK/ex {tote/totq:.4f}; 579/ex {tot579/totq:.4f}")
print(f"\nH1006q: {okq}/3 -> {'TAK' if okq == 3 else 'NIE'}")
print(f"H1006w (GLOWNA): {okw}/30 -> {'TAK' if okw == 30 else 'NIE'}")
print(f"H1006t: {okt}/3 -> {'TAK' if okt == 3 else 'NIE'}   [{time.time()-t0:.0f} s]")
