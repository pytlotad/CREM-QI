# Audit 1241: kappa of the spinless Ps levels from the Darwin Lagrangian with exact kinetics (Pair of cdarw817, atomic units: m = 1,
# kq = -1, c = C, hbar = 1) on the Langer tori (J_r, L) = (1/2, 1/2) [1S] and (3/2, 1/2) [2S]; target as ana1207 / ana1235:
# T = mu C^2 (f - 1) + mu/(2 n^2) - mu^2/(2M) (f - 1)^2 C^2, f Sommerfeld(J_r, L).  q = (D - T)/T with D = E - Mc^2 + mu/(2 n^2); kappa = q C^2.
# Usage: python3 kap1241.py [val]  (val: validations only).
import os, sys
D0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D0, '..', 'section-817'))
import mpmath as mp
from cdarw817 import Pair
mp.mp.dps = 40
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def level(p, Jr, L):
    Jr, L = mp.mpf(Jr), mp.mpf(L); n = Jr + L; E0 = p.M * p.c ** 2 - p.mu / (2 * n ** 2)
    d = p.mu / (2 * n ** 2) * mp.mpf('1e-3')
    return mp.findroot(lambda E: p.Jr(E, L) - Jr, (E0 - d, E0 + d), tol=mp.mpf(10) ** -30)
def tgt(Cv, Jr, L, mu=mp.mpf(.5), M=mp.mpf(2)):
    a = 1 / mp.mpf(Cv); f = (1 + a ** 2 / (Jr + mp.sqrt(mp.mpf(L) ** 2 - a ** 2)) ** 2) ** mp.mpf(-.5); n = mp.mpf(Jr) + L
    return mu * Cv ** 2 * (f - 1) + mu / (2 * n ** 2) - mu ** 2 / (2 * M) * (f - 1) ** 2 * Cv ** 2
# V1: no Darwin term, equal masses: level = closed form 2 m c^2 / sqrt(1 + k^2/(4c^2 (Jr + sqrt(L^2 - k^2/(4c^2)))^2))
p0 = Pair(1, 1, -1, 137, dar=0); E = level(p0, '0.5', '0.5'); k = 1; c = mp.mpf(137)
Ec = 2 * c ** 2 / mp.sqrt(1 + k ** 2 / (4 * c ** 2 * (mp.mpf(.5) + mp.sqrt(mp.mpf(.25) - k ** 2 / (4 * c ** 2))) ** 2))
v1 = abs((E - Ec) / (Ec - 2 * c ** 2)); P(f'V1 (bez Darwina, wzor zamkniety, 1S): wzgl. {mp.nstr(v1, 3)} -> {"TAK" if v1 < 1e-15 else "NIE"}')
# V2: one-body limit (M1 = 1e8): level relative part = Sommerfeld(mu) (target without BG, BG -> 0) to ~1/M
ph = Pair(1e8, 1, -1, 137, dar=1); E = level(ph, '0.5', '0.5'); mu = ph.mu; n = 1
a = 1 / c; f = (1 + a ** 2 / (mp.mpf(.5) + mp.sqrt(mp.mpf(.25) - a ** 2)) ** 2) ** mp.mpf(-.5); Ts = mu * c ** 2 * (f - 1) + mu / 2
Dh = E - ph.M * c ** 2 + mu / 2; v2 = abs((Dh - Ts) / Ts); P(f'V2 (granica jednego ciala M1 1e8, 1S): q {mp.nstr((Dh - Ts) / Ts, 4)} -> {"TAK" if v2 < 1e-6 else "NIE"}')
if len(sys.argv) > 1 and sys.argv[1] == 'val': sys.exit()
K = {}
for Cv in (137, 274):
    p = Pair(1, 1, -1, Cv, dar=1)
    for name, Jr in (('1S', '0.5'), ('2S', '1.5')):
        E = level(p, Jr, '0.5'); n = mp.mpf(Jr) + mp.mpf(.5); Dv = E - p.M * p.c ** 2 + p.mu / (2 * n ** 2); T = tgt(Cv, mp.mpf(Jr), mp.mpf(.5))
        q = (Dv - T) / T; K[name, Cv] = q * Cv ** 2
        P(f'  {name} C {Cv}: D {mp.nstr(Dv, 15)}, T {mp.nstr(T, 15)} (a.u.); q {mp.nstr(q, 6)}, kappa_D = q C^2 {mp.nstr(K[name, Cv], 6)}')
MEAS = {'1S': (1.167, None), '2S': (1.156, 1.131)}   # track after KAPPA -> 0 at C 137: 1S from 1207 (k4, k8), 2S from 1236
for name in ('1S', '2S'):
    r = K[name, 274] / K[name, 137]; m = MEAS[name][0]; d = float(K[name, 137] / m - 1)
    cls = 'Darwin' if abs(d) <= .10 else ('poza Darwinem' if abs(d) > .25 else 'posrednie')
    P(f'  {name}: kappa_D(274)/kappa_D(137) {mp.nstr(r, 5)}; tor {m} -> kappa_D/kappa_tor - 1 = {d:+.3f}: {cls}')
P('kanaly: bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(D0, 'out', 'kap1241.txt'), 'w').write('\n'.join(OUT) + '\n')
