# Audit 1279: toy prediction (before runs) for L7 (local979 RR 6) + classical zero-point noise on the relative motion.
# Energy E of the n = 2 orbit (J 2, L 3/2, e 0.6614) as a 1D process: drag of RR 6, dE = -FACC A W p1 p2 dt (p2 = clamp((E - E1N) / W), p1 = max(1 - p2, DELTA)),
# plus noise: classical energy diffusion from the harmonic k = 3 of the Kepler orbit (3 Omega = w at E2), d Var(E) / dt = (pi / 2) S(3 Omega) (3 Omega)^2 |X_3|^2,
# |X_3|^2 = sum over x, y of the Fourier amplitudes of r(t) at 3 Omega, S(omega) = FACC (2 / (3 pi)) omega^3 / C^3 (one-sided, per component; as 753 with K = FACC),
# only while |3 Omega(E) - w| < ZB w / 2.  Neglected (disclosed): the guiding lock (strong only for |J - 2| < ~0.01), changes of e and L, the noise drift
# (second order), the finite noise correlation time (~ 1 / band).  Inputs w, A, |d12|^2 from 980 (out/ana980.txt).  Each channel separately.
import os, math, numpy as np
from scipy.special import jv, jvp
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
C = 137.0; FACC = 3e5; e = 0.6614378278; ZB = 0.1 / 0.375; TDR = 1200.0
CH = {'F0': (0.374612, 1.6011e-08, 0.58733, 0.99945568), 'F1': (0.374612, 1.6011e-08, 0.58734, 0.99945568),
      'p-Ps': (0.187344, 8.0442e-09, 2.35933, 0.5), 'o-Ps': (0.187309, 8.0439e-09, 2.36056, 0.5)}
def X3sq(a): k = 3; return (a * 2 / k * jvp(k, k * e)) ** 2 + (a * 2 * math.sqrt(1 - e * e) / (k * e) * jv(k, k * e)) ** 2
P(f'1279 model zabawkowy (przed biegami); e {e}, k 3, FACC {FACC:.0e}, C {C}, pasmo ZB w = {ZB:.5f} w')
for ch, (w, A, d2, mu) in CH.items():
    G = FACC * A; tau = 1 / G; E2 = -mu / 8; E1 = E2 - w
    def Om(E): return (-2 * E) ** 1.5 / math.sqrt(mu)
    def DE(E):
        if E >= 0: return 0.0
        om = 3 * Om(E)
        if abs(om - w) >= ZB * w / 2: return 0.0
        a = -1 / (2 * E); S = FACC * 2 / (3 * math.pi) * om ** 3 / C ** 3; return math.pi / 2 * S * om * om * X3sq(a)
    a2 = -1 / (2 * E2); Rcl = X3sq(a2) / (2 * d2)
    Wq = G / 2; P(f'{ch}: w {w} Ha = {w * 27.211386245988:.4f} eV = {45.56335253 / w:.3f} nm; Gamma = FACC A {G:.4e} /j.a. (tau {tau:.1f} j.a.); okres n 2 {2 * math.pi / Om(E2):.1f} j.a.')
    P(f'   |X_3|^2 {X3sq(a2):.4f} wobec |d12|^2 {d2:.5f}: R_cl = D_E / (W_QM w^2) = |X_3|^2 / (2 |d12|^2) = {Rcl:.4f} (W_QM = Gamma / 2 jak 753)')
    lo = hi = None
    for x in np.linspace(-0.2, 0.2, 40001):
        if DE(E2 + x * w) > 0: lo = x if lo is None else lo; hi = x
    P(f'   pasmo szumu w p2: od {1 + lo:.4f} do {1 + hi:.4f} (poza nim szum nie dziala na orbite)')
    rng = np.random.default_rng(1279); M = 20000; dt = 0.25; T = 10 * tau; n = int(T / dt)
    for delta in (0.0, 1e-3):
        E = np.full(M, E2); th = np.full(M, np.nan); above = np.zeros(M, bool); grid = [0.25, 0.5, 1, 2, 4, 10]; rec = {}; sl = []
        def vD(E):
            Ec = np.minimum(E, -1e-12); om = 3 * (-2 * Ec) ** 1.5 / math.sqrt(mu); a = -1 / (2 * Ec); S = FACC * 2 / (3 * math.pi) * om ** 3 / C ** 3
            return np.where((E < 0) & (np.abs(om - w) < ZB * w / 2), math.pi / 2 * S * om * om * X3sq(a), 0.0)
        for i in range(n + 1):
            t = i * dt; p = (E - E1) / w; p2 = np.clip(p, 0, 1); p1 = np.maximum(1 - p2, delta)
            m = np.isnan(th) & (p <= 0.5); th[m] = t; above |= p > 1
            if t <= 0.5 * tau + 1e-9: sl.append((t, p2.mean()))
            for g in grid:
                if g not in rec and t >= g * tau - dt / 2: rec[g] = p2.mean()
            if i == n: rec.setdefault(10, p2.mean())
            if i == n: break
            E = E - FACC * A * w * p1 * p2 * dt + np.sqrt(vD(E) * dt) * rng.standard_normal(M)
        ts, ps = np.array(sl).T; s = np.polyfit(ts, ps, 1)[0]; ok = ~np.isnan(th); tt = th[ok] / tau
        P(f'   DELTA {delta:g}: nachylenie <p2> na [0; 0,5 tau] = {s / G:+.3f} Gamma; <p2> ' + ', '.join(f'{g} tau {rec[g]:.3f}' for g in grid)
          + f'; zejscie (p2 <= 1/2) do 10 tau {ok.mean():.3f}; t_half / tau mediana {np.median(tt):.2f}, CV {tt.std() / tt.mean():.2f}, min {tt.min():.2f}; kiedykolwiek p2 > 1: {above.mean():.3f}')
open(os.path.join(D, 'out', 'mod1279.txt'), 'w').write('\n'.join(OUT) + '\n')
