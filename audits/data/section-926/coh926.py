# Audit 926 arm Q: phase coherence of the psi field written on a prescribed precessing Kepler orbit (no dynamics; print only).
# Pre-registered in prereg926.txt.  Orbit: Kepler n, L (e = sqrt(1 - L^2 / n^2)), a = n^2 / mu, T = 2 pi n^3 / mu, rotated continuously by 2 pi p per
# cycle (prograde).  Source phase phi = 2 pi (n + d) c(t), c = cycle number + share of the integral of mu v^2 dt within the cycle (from pericentre).
# Field as in local923: write |v| dt G_W(x - r) e^{i phi} (cut 3 W), visible after TAUEX = 0,3 T, decaying e^{-GAM age}; sampled psi e^{-i phi} at the
# particle in Ne points of one cycle.  Z(d) = sum over the cycle; d* = argmax |Z(d)|; R_pred = d* / p - n; thps_pred = arg of the sum of unit phasors.
# d enters as e^{-i 2 pi d (K + dF)}, K = cycle difference, dF = share difference; kept to first order in 2 pi d dF (|2 pi d dF| < 1e-3).
# POPRAWKA 1 (prereg926.txt): main criterion d_s = slope of the unwrapped phase of S_K (sum over the evaluation cycle of the contributions of passes
# K cycles back) versus K, weighted fit over K = 3 .. K_max - 2; R_pred = d_s / p - n, thps_pred at d_s; argmax |Z| kept as report (R_max).
import sys, math, numpy as np
TW = 2 * math.pi
def kepler(n, L, mu, Nt):
    e = math.sqrt(max(0.0, 1 - (L / n) ** 2)); a = n * n / mu; T = TW * n ** 3 / mu; nm = TW / T
    tau = np.arange(Nt) * T / Nt; M = nm * tau; E = M.copy()
    for _ in range(100): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    Ed = nm / (1 - e * np.cos(E)); b = a * math.sqrt(1 - e * e)
    x = np.stack([a * (np.cos(E) - e), b * np.sin(E)], 1); v = np.stack([-a * np.sin(E) * Ed, b * np.cos(E) * Ed], 1)
    sp = np.hypot(v[:, 0], v[:, 1])
    # share of the integral of mu v^2 dt over the cycle (fine trapezoid on 8x grid, then sampled)
    f = 8; tf = np.arange(Nt * f + 1) * T / (Nt * f); Mf = nm * tf; Ef = Mf.copy()
    for _ in range(100): Ef = Ef - (Ef - e * np.sin(Ef) - Mf) / (1 - e * np.cos(Ef))
    Edf = nm / (1 - e * np.cos(Ef)); v2 = (a * np.sin(Ef) * Edf) ** 2 + (b * np.cos(Ef) * Edf) ** 2
    cum = np.concatenate([[0], np.cumsum(0.5 * (v2[1:] + v2[:-1]) * (T / (Nt * f)))]); F = (cum / cum[-1])[::f][:Nt]
    return dict(e=e, a=a, T=T, x=x, sp=sp, F=F, act=mu * cum[-1] / TW)
def run(n, L, mu, W, GAM, p, Nt=512, Ne=256, mem=8.0):
    o = kepler(n, L, mu, Nt); T = o['T']; dt = T / Nt; m0 = int(math.ceil(0.3 * T / dt)); Mx = int(math.ceil(mem / GAM / dt)) + m0
    g = np.arange(-Mx, Nt); idx = g % Nt; th = TW * p * g / Nt; c, s = np.cos(th), np.sin(th)
    X = np.stack([c * o['x'][idx, 0] - s * o['x'][idx, 1], s * o['x'][idx, 0] + c * o['x'][idx, 1]], 1)
    Kc = -(g // Nt); Fg = o['F'][idx]; spg = o['sp'][idx]; KM = int(Kc.max()) + 2
    ev = np.arange(0, Nt, Nt // Ne); S0 = np.zeros((len(ev), KM), complex); S1 = np.zeros((len(ev), KM), complex)
    for q, i in enumerate(ev):
        j0 = 0; j1 = i - m0 + Mx + 1   # deposits with g <= i - m0 (positions g = -Mx .. i - m0)
        d = X[j0:j1] - X[i + Mx]; d2 = d[:, 0] ** 2 + d[:, 1] ** 2; m = d2 <= 9 * W * W
        gi = g[j0:j1][m]; age = (i - gi) * dt - 0.3 * T
        w = spg[j0:j1][m] * dt * np.exp(-d2[m] / (2 * W * W) - GAM * age)
        dF = o['F'][i] - Fg[j0:j1][m]; K = Kc[j0:j1][m]
        z = w * np.exp(-1j * TW * n * dF)
        S0[q] = np.bincount(K, z.real, KM) + 1j * np.bincount(K, z.imag, KM); z1 = z * dF; S1[q] = np.bincount(K, z1.real, KM) + 1j * np.bincount(K, z1.imag, KM)
    Ks = np.arange(KM); A0 = S0.sum(0); A1 = S1.sum(0)
    def Z(dd): return np.sum(np.exp(-1j * TW * dd * Ks) * (A0 - 1j * TW * dd * A1))
    def Zi(dd): return (S0 - 1j * TW * dd * S1) @ np.exp(-1j * TW * dd * Ks)
    grid = np.linspace(-0.02, 0.02, 801); v = np.array([abs(Z(x)) for x in grid]); k = int(np.argmax(v)); lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    gr = (math.sqrt(5) - 1) / 2
    for _ in range(80):
        x1 = hi - gr * (hi - lo); x2 = lo + gr * (hi - lo)
        if abs(Z(x1)) > abs(Z(x2)): hi = x2
        else: lo = x1
    dmax = 0.5 * (lo + hi)
    kk = np.arange(3, KM - 2); ph = np.unwrap(np.angle(A0[kk])); wt = np.abs(A0[kk])
    sl = np.polyfit(kk, ph, 1, w=np.sqrt(wt))[0]; ds = sl / TW; res = ph - np.polyval(np.polyfit(kk, ph, 1, w=np.sqrt(wt)), kk)
    zi = Zi(ds); th_pred = float(np.angle(np.sum(zi / np.abs(zi)))); zm = Z(ds)
    return dict(n=n, L=L, mu=mu, W=W, GAM=GAM, p=p, e=o['e'], a=o['a'], T=T, act=o['act'], d=ds, R=ds / p - n, thps=th_pred, thZ=float(np.angle(zm)),
                amp=abs(zm), dmax=dmax, Rmax=dmax / p - n, rms=float(np.sqrt(np.average(res ** 2, weights=wt))), edge=k in (0, len(grid) - 1), KM=KM, Nt=Nt)
MUH = 1836.15267343 / 1837.15267343
CASES = [  # (label, n, L, mu, W, GAM, p, Nt)
    ('Q1 kolowa n1 W2', 1, 1.0, MUH, 2.0, 1e-3, 1.04e-4, 512),
    ('Q2 1S W0.1', 1, 0.5, MUH, 0.1, 1e-3, 1.04e-4, 2048),
    ('Q3 1S W1.6', 1, 0.5, MUH, 1.6, 1e-3, 1.04e-4, 512),
    ('Q3 1S W2', 1, 0.5, MUH, 2.0, 1e-3, 1.04e-4, 512),
    ('Q3 1S W3', 1, 0.5, MUH, 3.0, 1e-3, 1.04e-4, 512),
    ('Q4 1S W2 p2x', 1, 0.5, MUH, 2.0, 1e-3, 2.08e-4, 512),
    ('Q5 1S W2 G05', 1, 0.5, MUH, 2.0, 5e-4, 1.04e-4, 512),
    ('Q5 1S W2 G20', 1, 0.5, MUH, 2.0, 2e-3, 1.04e-4, 512),
    ('Q6 2S W2', 2, 0.5, MUH, 2.0, 1e-3, 1.0e-4, 1024),
    ('R Ps 1S W4', 1, 0.5, 0.5, 4.0, 1e-3, 1.0e-4, 512),
    ('R 1S W0.25', 1, 0.5, MUH, 0.25, 1e-3, 1.04e-4, 1024),
    ('R 1S W0.5', 1, 0.5, MUH, 0.5, 1e-3, 1.04e-4, 1024),
    ('R 1S W1', 1, 0.5, MUH, 1.0, 1e-3, 1.04e-4, 512)]
if __name__ == '__main__':
    sel = sys.argv[1:] or [c[0] for c in CASES]
    for lab, n, L, mu, W, G, p, Nt in CASES:
        if lab not in sel: continue
        r = run(n, L, mu, W, G, p, Nt)
        print(f"{lab:16s} | n {n} L {L} mu {mu:.6f} e {r['e']:.4f} a {r['a']:.4f} T {r['T']:.4f} act/n {r['act'] / n:.6f} W {W} GAM {G:.1e} p {p:.3e} Nt {Nt} cykle {r['KM']}"
              f" | d_s {r['d']:+.6e} R_pred {r['R']:+.4f} thps_pred {r['thps']:+.4f} argZ {r['thZ']:+.4f} rms fazy {r['rms']:.1e} | raport d* (max |Z|) {r['dmax']:+.6e} R_max {r['Rmax']:+.4f}" + (' KRAWEDZ' if r['edge'] else ''), flush=True)
