# Audit 1089: leading-order formula and continuous model (pre-prereg; report only).
# Zero-torque lock point of the psi field on a circular orbit (model of local1065 field: Gaussian kernel W cut at 3W, delay TAUEX, decay GAM).
import math
from scipy.integrate import quad
from scipy.optimize import brentq
def torque(J, a, om, W, GAM, TAUEX):
    T = 2 * math.pi / om; tot = 0.0; k = 1
    while True:
        # lobe around s = k T where chord d <= 3W
        smax = 2 * math.asin(min(1.0, 3 * W / (2 * a))) / om
        lo, hi = max(TAUEX, k * T - smax), k * T + smax
        f = lambda s: math.exp(-GAM * s) * math.cos(J * om * s) * math.sin(om * s) * math.exp(-a * a * (1 - math.cos(om * s)) / (W * W))
        v = quad(f, lo, hi, epsabs=0, epsrel=1e-13, limit=400)[0]; tot += v
        if math.exp(-GAM * k * T) < 1e-16: break
        k += 1
    return -tot
def lock(n, mu, W, GAM, TAUF=0.3, N0=None):
    a = n * n / mu; om = mu / n ** 3; TAUEX = TAUF * 2 * math.pi * (N0 or n) ** 3 / mu
    return brentq(lambda d: torque(n + d, a, om, W, GAM, TAUEX), -5e-3, 5e-3, xtol=1e-14) 
def lead(n, mu, W, GAM):
    a = n * n / mu; om = mu / n ** 3; T = 2 * math.pi / om; g = GAM * T; s = W / a
    return -(GAM / om) * (1 - (n * s) ** 2) * (1 - math.exp(-g)) / (2 * math.pi * n)
if __name__ == '__main__':
    MP = 1836.15267343; muH = MP / (MP + 1)
    for nm, n, mu, W in (('H n3', 3, muH, 2.0), ('H n2', 2, muH, 2.0), ('Ps n3', 3, 0.5, 4.0), ('Ps n2', 2, 0.5, 4.0)):
        print(f"{nm}: lead {lead(n, mu, W, 1e-3):+.4e} exact {lock(n, mu, W, 1e-3):+.4e}")
