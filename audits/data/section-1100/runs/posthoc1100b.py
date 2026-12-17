# Audit 1100 post hoc b: offset of L at GAM -> 0 against the classical anomalous term of the chi clock, and its level shift.
mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; C = 137.; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu)
# chi phase / 2 pi = J_r - 1/2 + MS2 (1 + p) - MS2 kap2 / C^2 * mu_orbit,  oint (v_t / r^2) dt / 2 pi = 1 / L^2 (L 1), p = 1 / (2 C^2 L^2): mismatch dL = -MS2 ... with kap2 (g) - kap2 (g needed) = 1/2
x = .5 * (k2 * 1. - .5) / C ** 2; print(f'kap2 {k2:.6f}; |MS2| (kap2 - 1/2) / C^2 = {x:.3e}; zmierzone przesuniecie L - 1 (H0 -> 0) +3.11e-08')
from mpmath import mp, mpf, sqrt as ms
mp.dps = 30; al = 1 / mpf(137); M = mpf(mu)
E = lambda L: HA * M * 137 ** 2 * ((1 + al ** 2 / (2 - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
print(f'przesuniecie poziomu 2P1/2 -> odchylka linii {float(E(1) - E(1 + mpf(3.11e-8))):+.2e} MHz; reszta odchylki przy A / 2 (-0,003) = tolerancja rozwiazania orbity 1e-11 w J ~ {1e-11 / 8 * HA:.3f} MHz')
