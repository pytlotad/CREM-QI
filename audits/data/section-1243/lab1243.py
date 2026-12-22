# Audit 1243: the exact Darwin torus (Pair of cdarw817, as 1241) labelled the way track 1116 locks it: canonical J = J_r,can + L_can = n
# (psi clock, CANON 1) and KINETIC radial action J_r,kin = (1/pi) int F v_r dr = 1/2 (chi clock RCLK 1: (p_rel.r^)(v_rel.r^), p kinetic).
# Validation: cycle time mean of the kinetic angular momentum r F v_t minus 1/2 vs the track's L column (1233 runs: -3.337e-5 at C 137,
# -8.121e-6 at C 274).  kappa_lab = q C^2 with q, target as 1241.  Usage: python3 lab1243.py
import os, sys
D0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D0, '..', 'section-817'))
import mpmath as mp
from cdarw817 import Pair
mp.mp.dps = 30
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
class PairK(Pair):
    def parts(s, r, E, L):   # (kinetic p_r, canonical p_r, kinetic L, 1/v_r) at r
        q = s.sq_of(r, E, L); vt = s.e_rs(r, q, L)[1]; F = s.F(q + vt ** 2); v = mp.sqrt(q) if q > 0 else mp.mpf(0)
        return F * v, (F - 4 * s.A(r)) * v, r * F * vt, (1 / v if q > 0 else mp.mpf(0))
    def acts(s, E, L):
        r1, r2 = s.turning(E, L)
        jk = mp.quad(lambda r: s.parts(r, E, L)[0], [r1, r2]) / mp.pi; jc = mp.quad(lambda r: s.parts(r, E, L)[1], [r1, r2]) / mp.pi
        tt = mp.quad(lambda r: s.parts(r, E, L)[3], [r1, r2]); lk = mp.quad(lambda r: s.parts(r, E, L)[2] * s.parts(r, E, L)[3], [r1, r2]) / tt
        return jk, jc, lk
def tgt(Cv, Jr, L, mu=mp.mpf(.5), M=mp.mpf(2)):
    a = 1 / mp.mpf(Cv); f = (1 + a ** 2 / (Jr + mp.sqrt(mp.mpf(L) ** 2 - a ** 2)) ** 2) ** mp.mpf(-.5); n = mp.mpf(Jr) + L
    return mu * Cv ** 2 * (f - 1) + mu / (2 * n ** 2) - mu ** 2 / (2 * M) * (f - 1) ** 2 * Cv ** 2
TRL = {137: -3.337e-5, 274: -8.121e-6}; TOR = {'1S': 1.167, '2S': 1.156}; DAR = {'1S': -0.744132, '2S': -0.685797}
K = {}
for name, n in (('1S', 1), ('2S', 2)):
    for Cv in (137, 274):
        p = PairK(1, 1, -1, Cv, dar=1); n_ = mp.mpf(n); Jrk = n_ - mp.mpf(.5)    # kinetic radial action = n - 1/2 (Langer S orbit: L 1/2)
        def F(E, L):
            jk, jc, lk = p.acts(E, L); return [jk - Jrk, jc + L - n_]
        E0 = p.M * p.c ** 2 - p.mu / (2 * n_ ** 2)
        E, L = mp.findroot(F, (E0, mp.mpf(.5)), tol=mp.mpf(10) ** -22)
        jk, jc, lk = p.acts(E, L); Dv = E - p.M * p.c ** 2 + p.mu / (2 * n_ ** 2); T = tgt(Cv, mp.mpf(n) - mp.mpf(.5), mp.mpf(.5)); q = (Dv - T) / T; K[name, Cv] = q * Cv ** 2
        P(f'  {name} C {Cv}: L_can - 1/2 {mp.nstr(L - .5, 5)}, J_r,can - J_r,kin {mp.nstr(jc - jk, 5)}, <L_kin> - 1/2 {mp.nstr(lk - .5, 5)}; q {mp.nstr(q, 6)}, kappa_lab {mp.nstr(K[name, Cv], 6)}')
        if name == '1S': P(f'     V (L_kin wobec kolumny L toru {TRL[Cv]:.4e}): stosunek {mp.nstr((lk - .5) / TRL[Cv], 5)}')
for name in ('1S', '2S'):
    k = float(K[name, 137]); d = k / TOR[name] - 1
    P(f'  {name}: kappa_lab {k:+.4f} (C 274: {float(K[name, 274]):+.4f}), Darwin kanoniczny {DAR[name]:+.4f}, tor {TOR[name]:+.3f}: kappa_lab / kappa_tor - 1 = {d:+.3f} -> {"etykieta" if abs(d) <= .10 else ("poza etykieta" if abs(d) > .25 else "posrednie")}')
P('kanaly: bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(D0, 'out', 'lab1243.txt'), 'w').write('\n'.join(OUT) + '\n')
