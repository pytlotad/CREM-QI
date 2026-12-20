# Audit 1169, rule H1169t: classical torus average of the two-body Darwin (Breit, spinless) perturbation
#   H1 = -(1/m1^3 + 1/m2^3) p^4 / (8 c^2) - (alpha / (2 m1 m2 c^2 r)) (p^2 + p_r^2)      (a.u., alpha = 1, c = C)
# over a Kepler orbit (n, L) of reduced mass mu, by quadrature in the eccentric anomaly, vs the closed form
#   E4 = (mu / c^2) [3 / (8 n^4) - 1 / (2 n^3 L) - nu / (8 n^4)],  nu = mu / M (Sommerfeld + Barker-Glover recoil, L-independent).
from mpmath import mp, mpf, quad, cos, sin, sqrt, pi
mp.dps = 30; OUT = []
def P(s): OUT.append(s); print(s, flush=True)
C = mpf(137); worst = mpf(0)
for m1 in (mpf('1836.15267343'), mpf(50), mpf(1)):
    m2 = mpf(1); M = m1 + m2; mu = m1 * m2 / M; nu = mu / M
    for n, L in ((2, 2), (2, 1), (2, mpf(3) / 2), (1, mpf(1) / 2), (3, 2)):
        a = n * n / mu; e = sqrt(1 - (mpf(L) / n) ** 2); E0 = -mu / (2 * n * n)
        def f(u):   # time average: dt ~ (1 - e cos u) du
            r = a * (1 - e * cos(u)); p2 = 2 * mu * (E0 + 1 / r); pr2 = p2 - mpf(L) ** 2 / r ** 2
            h = -(1 / m1 ** 3 + 1 / m2 ** 3) * p2 ** 2 / (8 * C ** 2) - (p2 + pr2) / (2 * m1 * m2 * C ** 2 * r)
            return h * (1 - e * cos(u))
        num = quad(f, [0, pi]) / pi; cf = mu / C ** 2 * (mpf(3) / (8 * n ** 4) - 1 / (2 * n ** 3 * mpf(L)) - nu / (8 * n ** 4))
        d = abs(num / cf - 1); worst = max(worst, d)
        P(f"M1 {float(m1):12.6f} nu {float(nu):.6e} n {n} L {float(L):.2f}: srednia torusa {float(num):+.15e} Ha, wzor {float(cf):+.15e}, |wzgl| {float(d):.1e}; czlon odrzutu {float(-mu * nu / (8 * n ** 4 * C ** 2)):+.6e} Ha")
P(f"H1169t: {'TAK' if worst <= 1e-10 else 'NIE'} (najwieksza roznica wzgledna {float(worst):.1e})")
import os; open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'deriv1169.txt'), 'w').write('\n'.join(OUT) + '\n')
