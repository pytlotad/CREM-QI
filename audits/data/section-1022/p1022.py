# Audit 1022: P3 phase on the EBK torus of ebkRadialWave1 (modules/crem_trajectory.hpp).  (A) the phase integral Phi of ebk1::mapping,
# copied 1:1 (GL8 nodes/weights, x = r1 + half (1 - cos th), h_th = pi / 4000); (B) Kepler orbit with angular momentum L at Bohr energy.
import math
X = [0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363]
W = [0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763]
def gl8(f, a, b):
    m, h = 0.5 * (a + b), 0.5 * (b - a); return h * sum(W[i] * (f(m - h * X[i]) + f(m + h * X[i])) for i in range(4))
def integ(f, a, b, hmax):
    k = max(1, math.ceil(abs(b - a) / hmax)); return sum(gl8(f, a + (b - a) * i / k, a + (b - a) * (i + 1) / k) for i in range(k))
def Phi(n, L):
    E = -0.5 / n ** 2; L2 = L * L; disc = math.sqrt(1 + 2 * E * L2)
    r1, r2 = (1 - disc) / (-2 * E), (1 + disc) / (-2 * E); half = 0.5 * (r2 - r1)
    Q = lambda x: 2 * E + 2 / x - L2 / (x * x) if x > 0 else 0.0
    gin = lambda th: math.sqrt(max(Q(r1 + half * (1 - math.cos(th))), 0.0)) * half * math.sin(th)
    return integ(gin, 0.0, math.pi, math.pi / 4000)
def orbit(n, L, N=200000):
    a = n * n; e = math.sqrt(1 - L * L / (n * n)); rp = a * (1 - e); T = 2 * math.pi * n ** 3; h = T / N
    def f(s):
        x, y, vx, vy, P, Pr = s; r2 = x * x + y * y; r = math.sqrt(r2); r3 = r2 * r
        vr = (x * vx + y * vy) / r
        return (vx, vy, -x / r3, -y / r3, vx * vx + vy * vy, vr * vr)
    s = (rp, 0.0, 0.0, L / rp, 0.0, 0.0)
    for _ in range(N):
        k1 = f(s); k2 = f(tuple(s[i] + h / 2 * k1[i] for i in range(6))); k3 = f(tuple(s[i] + h / 2 * k2[i] for i in range(6)))
        k4 = f(tuple(s[i] + h * k3[i] for i in range(6))); s = tuple(s[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6))
    return s[4] / (2 * math.pi), s[5] / (2 * math.pi), math.hypot(s[0] - rp, s[1])
A = B = C = Dd = True
print('n l  L-wybor      L          J_r(A)=2Phi/2pi   n-L          |A-(n-L)|  P3/2pi(B)      radial(B)      domkn.')
for n in (1, 2, 3):
    for l in range(n):
        nr = n - l - 1
        for name, L in (('Langer', l + 0.5), ('sqrt(l(l+1))', math.sqrt(l * (l + 1))), ('l', float(l))):
            Jr = 2 * Phi(n, L) / (2 * math.pi); err = abs(Jr - (n - L))
            tol = 1e-9 if L > 0 else 1e-6; A &= err <= tol
            if L > 0:
                p3, rad, c = orbit(n, L); B &= abs(p3 - n) <= 1e-8 and abs(rad - (n - L)) <= 1e-8
                bs = '%.10f   %.10f   %.0e' % (p3, rad, c)
            else: bs = 'L = 0: orbita radialna, tylko (A)'
            print('%d %d  %-12s %.6f   %.10f   %.6f   %.1e    %s' % (n, l, name, L, Jr, n - L, err, bs))
            if name == 'Langer':
                chk = Phi(n, L) / (math.pi * (2 * nr + 1) / 2); Dd &= abs(Jr - (nr + 0.5)) <= 1e-9 and abs(chk - 1) <= 1e-9
                print('      kontrola fazy ebk1::mapping Phi / (pi s0^2 / 2) = %.12f; J_r - (n_r + 1/2) = %+.1e' % (chk, Jr - (nr + 0.5)))
            if name == 'sqrt(l(l+1))':
                dl = Jr - (nr + 0.5); an = l + 0.5 - math.sqrt(l * (l + 1)); C &= abs(dl - an) <= (1e-9 if l > 0 else 1e-6)
                print('      chybienie bez Langera J_r - (n_r + 1/2) = %.10f, l + 1/2 - sqrt(l(l+1)) = %.10f' % (dl, an))
print('l 3 analitycznie: Delta = %.10f' % (3.5 - math.sqrt(12)))
for k, v in (('H1022a', A), ('H1022b', B), ('H1022c', C), ('H1022d', Dd)): print('%s: %s' % (k, 'TAK' if v else 'NIE'))
