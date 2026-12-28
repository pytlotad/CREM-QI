# Audit 1394: 1S torus in a static electric field -- secular (L, g) model with Sommerfeld precession; polarizability.
import os, math
import numpy as np
from scipy import integrate, optimize
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1394.txt')
c = 137.035999; al = 1 / c; AU_VCM = 5.14220675e9; AU_S = 2.4188843e-17
Lines = []; P = Lines.append
def H0(L):   # Sommerfeld, n_r = 1 - L, minus the nonrelativistic -1/2 (constant), in a.u.
    x = al * al / (1 - L + math.sqrt(L * L - al * al)) ** 2
    q = math.sqrt(1 + x)
    return -c * c * x / (q * (1 + q)) + 0.5   # c^2 (1/q - 1) without cancellation
def dH0(L, h=1e-6): return (H0(L + h) - H0(L - h)) / (2 * h)
def D(L): return 1.5 * math.sqrt(max(0.0, 1 - L * L))
L0 = 0.5
Om = dH0(L0); Tp = 2 * math.pi / Om
P(f'H0(1/2) - (-1/2) = {H0(L0):.10e} j.a.; Omega(1/2) = {Om:.6e} j.a. (2 alpha^2 = {2 * al * al:.6e}); okres precesji {Tp:.4e} j.a. = {Tp * AU_S * 1e12:.4f} ps')
# G1: first-order mean over g of D F cos g = 0 (exact); report
P('G1: <D F cos g>_g = 0 dokladnie; okres precesji << czas pomiaru (us - ms)')
# analytic second order: <H2> = (1/4) d/dL (D^2 / Omega) * F^2  (sign as Lie series; checked numerically)
f = lambda L: D(L) ** 2 / dH0(L)
k_an = 0.25 * (f(L0 + 1e-4) - f(L0 - 1e-4)) / 2e-4
P(f'analitycznie: Delta E / F^2 = +-(1/4) d/dL(D^2 / Omega) = {k_an:.6e}  -> |alpha_pol| = {2 * k_an:.6e} j.a.')
def level_energy(F, J=0.5):
    # rotating level set: L(g) solves H0(L) + D(L) F cos g = E; find E with (1/2pi) int L dg = J
    def Lof(E, g):
        return optimize.brentq(lambda L: H0(L) + D(L) * F * math.cos(g) - E, 0.05, 0.95, xtol=1e-15, rtol=1e-15)
    def Jof(E):
        gs = np.linspace(0, 2 * math.pi, 257)[:-1]
        return np.mean([Lof(E, g) for g in gs])
    E0 = H0(J)
    lo, hi = E0 - 50 * F * F * abs(k_an) - 1e-14, E0 + 50 * F * F * abs(k_an) + 1e-14
    return optimize.brentq(lambda E: Jof(E) - J, lo, hi, xtol=1e-18, rtol=1e-15) - E0
res = {}
for F in (1e-7, 3e-7, 1e-6):
    dE = level_energy(F); res[F] = dE
    P(f'F {F:.0e} j.a. ({F * AU_VCM:.3e} V/cm): Delta E {dE:+.6e} j.a.; Delta E / F^2 {dE / F**2:+.6e}; alpha_pol = -2 Delta E / F^2 = {-2 * dE / F**2:+.6e} j.a.')
apol = -2 * res[1e-7] / 1e-14
G3 = abs(abs(res[1e-7] / 1e-14) / abs(k_an) - 1) < 0.01
P(f'G3: numeryka / analityka przy 1e-7 = {abs(res[1e-7] / 1e-14) / abs(k_an):.5f}')
meas = [(4.503, 0.049, 'posrednio'), (4.0, 1.3, 'bezposrednio (Scheffers, Stark)')]
for v, s, n in meas: P(f'pomiar {n}: {v}({s}) j.a.; prototyp plasko {apol:+.4e} -> stosunek {apol / v:+.1f}, z {(apol - v) / s:+.1f}')
avg = apol * 2 / 3
P(f'raport: srednia orientacyjna (2/3, plaszczyzna nieruchoma) {avg:+.4e} j.a., stosunek do 4,503: {avg / 4.503:+.1f}')
Fc = Om / D(L0)
P(f'raport: F_c = Omega / D(1/2) = {Fc:.4e} j.a. = {Fc * AU_VCM:.4e} V/cm')
# Ps: mu = 1/2 -> lengths x2, energies x1/2, Omega scales x1/2 (same in pair units); alpha_pol scales as a^3 * (pair a.u.) -> x 8
P(f'raport Ps (p-Ps = o-Ps z konstrukcji; bez pomiaru): alpha_pol ~ 8 x wodor = {8 * apol:+.4e} j.a. (skala mu^-3), F_c x 1/4')
G2 = abs(apol) > 100 * 4.503 and abs((apol - 4.0) / 1.3) > 100
P(f'G1: TAK'); P(f'G2 (GLOWNA): {"TAK" if G2 else "NIE"}'); P(f'G3: {"TAK" if G3 else "NIE"}')
open(OUT, 'w').write('\n'.join(Lines) + '\n'); print('\n'.join(Lines))
