# Audit 1219: Airy scale of the turning points versus the local-field width W = a0 / (2 mu) of track 1116 (rules H1219k, H1219g; prereg1219.txt).
import os, mpmath as mp
mp.mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
xs = [mp.mpf(x) for x in (5, 8, 12, 20, 30, 50)]; dev = max(abs(mp.airyai(-x) * mp.sqrt(mp.pi) * x ** mp.mpf(.25) - mp.cos(mp.mpf(2) / 3 * x ** mp.mpf(1.5) - mp.pi / 4)) for x in xs)
P(f"H1219k: {'TAK' if dev <= .01 else 'NIE'} (max |Ai(-x) sqrt(pi) x^1/4 - cos(2/3 x^3/2 - pi/4)| dla x 5..50 = {mp.nstr(dev, 3)}; faza -pi/4 na punkt zwrotny)")
ok = True; rows = []
for lab, mu in (('wodor', mp.mpf('1836.15267343') / mp.mpf('1837.15267343')), ('Ps', mp.mpf(1) / 2)):
    W = 1 / (2 * mu)
    for st, n, L in (('1S (1, 1/2)', 1, mp.mpf(1) / 2), ('2S (2, 1/2)', 2, mp.mpf(1) / 2), ('2P (2, 3/2)', 2, mp.mpf(3) / 2), ('2P1/2 tor 1116 (2, 1)', 2, mp.mpf(1)), ('3D (3, 5/2)', 3, mp.mpf(5) / 2)):
        e = mp.sqrt(1 - (L / n) ** 2); a = n ** 2 / mu
        for tp, r in (('peri', a * (1 - e)), ('apo', a * (1 + e))):
            F = abs(1 / r ** 2 - L ** 2 / (mu * r ** 3)); l = (1 / (2 * mu * F)) ** (mp.mpf(1) / 3); ok &= l / W >= 3
            P(f'  {lab:5s} {st:22s} {tp:4s}: r_t {mp.nstr(r, 6):>9s}  |F| {mp.nstr(F, 5):>10s}  l {mp.nstr(l, 5):>7s}  W {mp.nstr(W, 4):>6s}  l/W {mp.nstr(l / W, 4):>6s}  l/r_t {mp.nstr(l / r, 4)}')
P(f"H1219g (GLOWNA): {'TAK' if ok else 'NIE'} (l / W >= 3 we wszystkich punktach zwrotnych)")
P('kanaly: bez spinu -- wodor F = 0 = F = 1, p-Ps = o-Ps z konstrukcji; wodor i Ps osobno przez mu')
open(os.path.join(D, 'out', 'ana1219.txt'), 'w').write('\n'.join(OUT) + '\n')
