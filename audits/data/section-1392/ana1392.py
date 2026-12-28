# Audit 1392: what else the 1370 ensemble (uniform in L^2, E = -1/2) gives: positions, moments, mean contact, decay-curve shape.
import os, math
import numpy as np
from scipy import integrate
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1392.txt')
L_ = []; P = L_.append
rng = np.random.default_rng(1392); N = 1_000_000
L = np.sqrt(rng.random(N)); e = np.sqrt(np.clip(1 - L * L, 0, 1)); M = 2 * np.pi * rng.random(N)
E = M.copy()
for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
r = 1 - e * np.cos(E); p = np.sqrt(np.clip(2 / r - 1, 0, None))
def ks(x, cdf):
    x = np.sort(x); n = len(x); F = cdf(x)
    return max(np.max(np.arange(1, n + 1) / n - F), np.max(F - np.arange(0, n) / n))
cdf_p = lambda q: (2 / np.pi) * (np.arctan(q) - q * (1 - q * q) / (3 * (1 + q * q) ** 2)) * 1.0
# exact 1s momentum CDF: density (32/pi) q^2/(1+q^2)^4
qq = np.linspace(0, 60, 600001); dens = 32 / np.pi * qq ** 2 / (1 + qq ** 2) ** 4
cum = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(qq))])
cdf_p = lambda q: np.interp(q, qq, cum)
ks_p = ks(p, cdf_p)
cdf_r = lambda x: 1 - np.exp(-2 * x) * (1 + 2 * x + 2 * x * x)
ks_r = ks(r, cdf_r)
# classical radial density, exact quadrature
norm = integrate.quad(lambda x: x * x * math.sqrt(2 / x - 1), 0, 2)[0]
mom = lambda f: integrate.quad(lambda x: f(x) * x * x * math.sqrt(2 / x - 1), 0, 2, limit=200)[0] / norm
m = {'<1/r>': (mom(lambda x: 1 / x), 1.0), '<1/r^2>': (mom(lambda x: 1 / x ** 2), 2.0), '<r>': (mom(lambda x: x), 1.5), '<r^2>': (mom(lambda x: x * x), 3.0)}
P(f'P1 KS |p| od 1s (MC N 1e6): {ks_p:.2e}')
P(f'P2 KS r od 1s (MC): {ks_r:.4f}; udzial 1s przy r > 2: {13 * math.exp(-4):.4f}, zespol: {np.mean(r > 2):.4f}; P(r) w kwadraturze norm {norm:.6f}')
for k, (c, q) in m.items(): P(f'P3 {k}: zespol {c:.6f} (MC {np.mean({"<1/r>": 1 / r, "<1/r^2>": 1 / r ** 2, "<r>": r, "<r^2>": r * r}[k]):.4f})  1s {q}  wzgl {c / q - 1:+.4f}')
rho = integrate.quad(lambda x: 2 * x / (2 * x), 0, 1)[0]
P(f'P4 <rho> = int 2L / (2L) dL = {rho:.9f}')
S = lambda t: integrate.quad(lambda x: 2 * x * math.exp(-t / (2 * x)), 0, 1, limit=200)[0]   # t in units of tau1
dS = lambda t: -integrate.quad(lambda x: math.exp(-t / (2 * x)), 0, 1, limit=200)[0]
ch = {'p-Ps': (125.161446, 125.142349, 0.026623, 'ps', 0.3210, 250.2), 'o-Ps': (142.045709, 142.037384, 0.025836, 'ns', 0.3128, 283.5)}
tg = np.linspace(1, 5, 401)
lnS = np.log([S(t) for t in tg]); slope = np.polyfit(tg, lnS, 1)[0]
ratio_fit = -1 / slope
loc = {t: -S(t) / dS(t) for t in (1, 3, 5)}
P(f'P5 bez dryfu: S(1) {S(1):.4f}, S(5) {S(5):.4f}; tau_loc/tau1 przy 1, 3, 5: ' + ', '.join(f'{loc[t]:.4f}' for t in (1, 3, 5)) + f'; tau_fit/tau1 [1, 5]: {ratio_fit:.4f}')
H4 = True
for k, (t1, tm, sg, u, w, tK) in ch.items():
    tf = ratio_fit * t1; z = (tf - tm) / sg; H4 &= abs(z) >= 100
    S6 = (1 - w) * np.exp(-tg * t1 / t1) + w * np.exp(-tg * t1 / tK)
    tf6 = -t1 / np.polyfit(tg, np.log(S6), 1)[0]; z6 = (tf6 - tm) / sg
    P(f'  {k}: bez dryfu tau_fit {tf:.4f} {u} z {z:+.0f}; tau_loc 1/3/5: ' + ', '.join(f'{loc[t] * t1:.3f}' for t in (1, 3, 5)) +
      f'  | P6 z dryfem i siodlem (w {w}): tau_fit {tf6:.4f} {u} z {z6:+.0f}')
H1 = ks_p <= 3e-3 and abs(m['<1/r>'][0] - 1) < 1e-3 and abs(m['<1/r^2>'][0] / 2 - 1) < 1e-3
H2 = ks_r >= 0.1; H3 = abs(rho - 1) < 1e-6
P(f'H1 (kontrola): {"TAK" if H1 else "NIE"}'); P(f'H2: {"TAK" if H2 else "NIE"}'); P(f'H3: {"TAK" if H3 else "NIE"}'); P(f'H4 (GLOWNA): {"TAK" if H4 else "NIE"}')
open(OUT, 'w').write('\n'.join(L_) + '\n'); print('\n'.join(L_))
