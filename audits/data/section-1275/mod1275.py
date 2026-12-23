# Audit 1275: predictions of the ring model of 1274 for starts below n = 1 (J 0.30 / 0.50 / 0.80 / 0.90, capture from 0.95) -> out/mod1275.txt.
# Same physics as mod1274.v_model (local878 field write / read on a stationary circular orbit of action J), but the memory integral is summed
# over orbits exactly: the integrand at s + T equals the integrand at s times e^{-(GAM + i J omega) T}, so one period times 1/(1 - that factor).
# (mod1274 samples the whole memory 40/GAM point by point; at J 0.3 that needs ~6 GB.)  Check: J 1.40 / 1.60 must give the 1274 values.
import os, sys, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..', 'section-1274')); import mod1274 as m
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def v(J, sp, tauf=0.3, N0=None, npp=4000):
    mu, W = m.SYS[sp]; gam = m.GAM; kap = -0.2 * gam * gam / mu; N0 = J if N0 is None else N0
    R, om, vv = J * J / mu, mu / J ** 3, 1 / J; T = 2 * math.pi / om; tau = tauf * 2 * math.pi * N0 ** 3 / mu
    s = np.linspace(tau, tau + T, npp, endpoint=False); ds = s[1] - s[0]; a = -om * s
    y = np.stack([R * np.cos(a), R * np.sin(a)], 1); dvec = np.array([R, 0.0]) - y; d2 = (dvec ** 2).sum(1)
    g = np.exp(-d2 / (2 * W * W)) * (d2 <= 9 * W * W)
    amp = vv / (math.sqrt(2 * math.pi) * W) * np.exp(-gam * (s - tau)) * g
    one = ((-(dvec[:, 1]) / (W * W)) * amp * np.exp(-1j * J * om * s)).sum() * ds
    return R * kap * (one / (1 - np.exp(-(gam + 1j * J * om) * T))).real
def tcap(j0, sp, j1=0.995, N0=None):
    Js = np.linspace(j0, j1, 300); return float(np.trapezoid(1 / np.array([v(x, sp, N0=N0) for x in Js]), Js))
if __name__ == '__main__':
    from scipy.optimize import brentq
    for sp in ('H', 'Ps'):
        P(f"{sp}: kontrola 1,40 / 1,60: {v(1.4, sp):+.4e} {v(1.6, sp):+.4e} (mod1274 -2,458e-08 / +1,486e-08 H, -4,938e-08 / +2,974e-08 Ps)")
        P(f"{sp}: v(J) " + '; '.join(f'{J:.2f} {v(J, sp):+.3e}' for J in (0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95, 1.05, 1.10)))
        P(f"{sp}: bez opoznienia zapisu (TAUF 0) " + '; '.join(f'{J:.2f} {v(J, sp, tauf=0.0):+.3e}' for J in (0.10, 0.30, 0.50, 0.80)))
        P(f"{sp}: zera v: dolna granica basenu n = 1 {brentq(lambda J: v(J, sp), 0.3, 0.45):.4f}; poziom {brentq(lambda J: v(J, sp), 0.97, 1.02):.4f}")
        P(f"{sp}: PRZEWIDYWANIA G: " + '; '.join(f'{J:.2f} {v(J, sp):+.3e}' for J in (0.30, 0.50, 0.80, 0.90)))
        P(f"{sp}: PRZEWIDYWANIE L: czas 0,95 -> 0,995 (tau z J) {tcap(0.95, sp):.3e}; z tau stalym T0(0,95) {tcap(0.95, sp, N0=0.95):.3e}")
    open(os.path.join(D, 'out', 'mod1275.txt'), 'w').write('\n'.join(OUT) + '\n')
