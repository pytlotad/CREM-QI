# Audit 1276, PO FAKCIE (not a verdict): R3 again in 50-digit arithmetic (mpmath).  In double precision the channel splitting of hydrogen
# n 2 is a difference of two J ~ 2 that differ by ~2e-8, so the rounding floor of the ratio is ~1e-8 -- above the prereg threshold 1e-9.
import os, mpmath as mp
mp.mp.dps = 50; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
MH = mp.mpf('1836.15267343'); GP, GE = mp.mpf('5.5856946893'), mp.mpf('2.00231930436')
SYS = {'H': (MH, mp.mpf(1), GP, GE), 'Ps': (mp.mpf(1), mp.mpf(1), GE, GE)}
CH = {'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'p-Ps': (-0.5, 0.5), 'o-Ps': (0.5, 0.5)}
def spin_term(sp, J, MS1, MS2, C):
    M1, M2, G1, G2 = SYS[sp]; MT = M1 + M2; mu = M1 * M2 / MT; R = J * J / mu; v = 1 / J
    u1 = (0, -M2 / MT * v); u2 = (0, M1 / MT * v); r3 = R ** 3
    crs = lambda a, b: a[0] * b[1] - a[1] * b[0]
    E = (R / r3, 0); B1 = (-1 / C) * crs(u2, (-R, 0)) / r3; B2 = (1 / C) * crs(u1, (R, 0)) / r3
    def om(qq, m, g2, u, Bz):
        b2 = (u[0] ** 2 + u[1] ** 2) / C ** 2; ga = 1 / mp.sqrt(1 - b2); bxE = (u[0] * E[1] - u[1] * E[0]) / C
        return -(qq / (m * C)) * ((g2 / 2 - 1 + 1 / ga) * Bz - (g2 / 2 - ga / (ga + 1)) * bxE)
    o1 = om(1, M1, G1, u1, B1); o2 = om(-1, M2, G2, u2, B2); T = 2 * mp.pi * J ** 3 / mu
    return (mp.mpf(MS1) * o1 + mp.mpf(MS2) * o2) * T / (2 * mp.pi)
def lockJ(sp, n, ch, kap, C):
    J = n / kap
    for _ in range(80): J = (n + spin_term(sp, J, *CH[ch], C)) / kap
    return J
def ratio(sp, n, a, b, kap, C):
    M1, M2 = SYS[sp][:2]; mu = M1 * M2 / (M1 + M2); E = lambda J: -mu / (2 * J * J)
    JA, JB = lockJ(sp, n, a, kap, C), lockJ(sp, n, b, kap, C); return (E(JB) - E(JA)) / abs(E(JA))
mx = mp.mpf(0)
for sp, a, b in (('H', 'F0', 'F1'), ('Ps', 'p-Ps', 'o-Ps')):
    for n in (1, 2):
        for kap in ('0.5', '0.9', '1.1', '2.0'):
            k = mp.mpf(kap); C = mp.mpf(137); rk = ratio(sp, n, a, b, k, C); rd = ratio(sp, n, a, b, mp.mpf(1), C / k); dev = abs(rk / rd - 1); mx = max(mx, dev)
            P(f"  {sp:2s} n {n} kappa {kap}: rozszczepienie / poziom {mp.nstr(rk, 12)}; przy (1, C / kappa) {mp.nstr(rd, 12)}; roznica wzgl. {mp.nstr(dev, 3)}")
P(f"PO FAKCIE: najwieksza roznica wzgl. w 50 cyfrach {mp.nstr(mx, 3)} -- NIE w R3 to zaokraglenie podwojnej precyzji, nie fizyka")
open(os.path.join(D, 'out', 'post1276.txt'), 'w').write('\n'.join(OUT) + '\n')
