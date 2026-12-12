# Audit 1020: control computation for P3 phase d psi/dt = m v^2 / hbar on a Kepler orbit (mu = k = hbar = 1, 2D, RK4).
# For action J = n (any real n) and eccentricity e: phase per orbit / 2 pi and <m v^2> / (hbar omega), omega = 1 / n^3.
import math
def run(n, e, N=200000):
    a = n * n; T = 2 * math.pi * n ** 3; h = T / N
    x, y = a * (1 - e), 0.0; vx, vy = 0.0, math.sqrt((1 + e) / (a * (1 - e)))   # periapsis start
    def f(s):
        x, y, vx, vy, ph = s; r3 = (x * x + y * y) ** 1.5
        return (vx, vy, -x / r3, -y / r3, vx * vx + vy * vy)
    s = (x, y, vx, vy, 0.0)
    for _ in range(N):
        k1 = f(s); k2 = f(tuple(s[i] + h / 2 * k1[i] for i in range(5))); k3 = f(tuple(s[i] + h / 2 * k2[i] for i in range(5)))
        k4 = f(tuple(s[i] + h * k3[i] for i in range(5))); s = tuple(s[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(5))
    ph = s[4]; omega = 2 * math.pi / T
    return ph / (2 * math.pi), (ph / T) / omega, math.hypot(s[0] - a * (1 - e), s[1])
ok = True
print('n     e     faza/2pi        <mv^2>/(hbar w)   (domkniecie orbity)')
for n in (1.0, 2.0, 1.37):
    for e in (0.0, 0.5, 0.9):
        p, q, c = run(n, e); ok &= abs(p - n) <= 1e-8 and abs(q - n) <= 1e-8
        print('%-5.2f %-5.2f %.12f  %.12f  %.1e' % (n, e, p, q, c))
print('tekst referatu: <mv^2/hbar> = 2B/(n hbar); przy n = 2: 2B/(n hbar) / omega = n^2 = 4, rachunek: n = 2 (B = 1/2, omega = 1/n^3)')
print('H1020a: %s' % ('TAK' if ok else 'NIE'))
