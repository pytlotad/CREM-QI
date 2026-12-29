# Audit 1406: static polarizability of hydrogen 1S from rule Q (allowed Langer tori, L <= n - 1/2) and rule B (Born correspondence:
# tau d/dJ -> difference between allowed tori; matrix element = Fourier component of the classical orbit at the midpoint torus).
# Second-order classical energy with rule B = Kramers-Heisenberg sum over allowed upward transitions 1s -> n'p only:
#   tau = 0 (periapsis rotation, L 1/2 -> 3/2 at n = 1) absent by rule Q; downward terms absent (no lower torus); l -> l - 1 absent.
#   1s -> n'p: midpoint n_m = (1 + n')/2, L_m = 1 (= l_>, rule B midpoint), harmonic tau = n' - 1, co-rotating circular component.
# alpha = (2/3) sum S_n' / (E_n' - E_1), S = |c_co|^2 = (X + Y)^2 / 8,  X = (2a/tau) J'_tau(tau e),  Y = (2a sqrt(1-e^2)/(tau e)) J_tau(tau e).
import numpy as np
from scipy.special import jv, jvp
from scipy.optimize import brentq
MEAS, DMEAS = 4.503, 0.049          # Schwerdtfeger, Nagle, Mol. Phys. 117, 1200 (2019), indirect
MU_H = 0.99945567942476277           # reduced mass of hydrogen (as in the prototype header)

def XY(nm, Lm, tau):
    a = nm * nm; e = np.sqrt(1.0 - (Lm / nm) ** 2)
    X = 2 * a / tau * jvp(tau, tau * e); Y = 2 * a * np.sqrt(1 - e * e) / (tau * e) * jv(tau, tau * e)
    return X, Y

def numXY(a, e, tau, K=20000):
    M = (np.arange(K) + 0.5) * 2 * np.pi / K
    E = np.array([brentq(lambda E: E - e * np.sin(E) - m, m - 1.5, m + 1.5) for m in M])
    x = a * (np.cos(E) - e); y = a * np.sqrt(1 - e * e) * np.sin(E)
    return 2 * np.mean(x * np.cos(tau * M)), 2 * np.mean(y * np.sin(tau * M))

out = []
# K1: Bessel series = numerical Fourier of the Kepler orbit
nm, Lm = 1.5, 1.0; a = nm * nm; e = np.sqrt(1 - (Lm / nm) ** 2); worst = 0.0
for tau in range(1, 6):
    X, Y = XY(nm, Lm, tau); Xn, Yn = numXY(a, e, tau)
    worst = max(worst, abs(X - Xn) / abs(X), abs(Y - Yn) / abs(Y))
out.append('K1 (szereg Bessela = numeryczny Fourier orbity, a 2,25, e %.6f, tau 1-5): max wzgl. %.2e -> %s' % (e, worst, 'TAK' if worst <= 1e-8 else 'NIE'))

def alpha(N, comp=+1):
    s = 0.0; f = 0.0; terms = []
    for n2 in range(2, N + 1):
        X, Y = XY((1 + n2) / 2.0, 1.0, n2 - 1)
        S = (X + comp * Y) ** 2 / 8.0; dE = 0.5 - 0.5 / n2 ** 2
        s += S / dE; f += 2.0 / 3.0 * dE * S
        if n2 <= 6: terms.append((n2, S, 2.0 / 3.0 * S / dE, 2.0 / 3.0 * dE * S))
    return 2.0 / 3.0 * s, f, terms

aN, fN, T = alpha(2000); a2N, f2N, _ = alpha(4000)
conv = abs(a2N - aN) / a2N
out.append('K2 (zbieznosc N 2000 -> 4000): alpha %.8f -> %.8f, wzgl. %.2e -> %s' % (aN, a2N, conv, 'TAK' if conv <= 1e-4 else 'NIE'))
for n2, S, c, f in T:
    out.append('   1s -> %dp: S = sum_m |<r>|^2 (Born) %.6f; wklad do alpha %.6f; f %.6f' % (n2, S, c, f))
aH = a2N / MU_H ** 3
out.append('alpha_B (reguly Q + B, czesc zwiazana, masa nieskonczona) = %.6f j.a.; suma f (zwiazane) %.6f' % (a2N, f2N))
out.append('alpha_B wodor (x 1/mu^3, mu %.8f) = %.6f j.a.; pomiar %.3f(%d) j.a. -> stosunek %.4f, odchylka %+.1f sigma' %
           (MU_H, aH, MEAS, round(DMEAS * 1000), aH / MEAS, (aH - MEAS) / DMEAS))
ok = 0.9 <= aH / MEAS <= 1.1
out.append('H1406 (GLOWNA, 0,9 <= alpha_B / pomiar <= 1,1): %s' % ('TAK' if ok else 'NIE'))
ac, fc, _ = alpha(4000, -1)
out.append('raport: skladowa przeciwbiezna (l -> l - 1, zakazana regula Q) dalaby %.6f j.a. (f %.6f) -- tylko diagnostyka' % (ac, fc))
out.append('raport: porownanie -- bez reguly (1396, orbita 3D) 2,535e4 j.a.; sztywny peryapsis (1398) 1,946 j.a.; Q + B %.4f j.a.' % aH)
out.append('raport: Ps (mu = 1/2): alpha x 8 = %.4f j.a. (prognoza, pomiaru brak); p-Ps = o-Ps i wodor F = 0 = F = 1 z konstrukcji (spin nie wchodzi do reguly)' % (8 * a2N))
print('\n'.join(out))
