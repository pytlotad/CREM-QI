# Audit 1248: exact Darwin (Pair of cdarw817, as 1241 / 1243) on the 2P orbit of Ps (n 2, L 3/2):
# kappa_D,kan -- canonical labels J_r = 1/2, L = 3/2 (as kap1241); kappa_lab -- track labels: canonical J = 2, KINETIC J_r = 1/2 (as lab1243).
# Target Sommerfeld(J_r 1/2, L 3/2) + BG; kappa = q C^2.  Writes out/dar1248.txt and out/dar1248.json.
import os, sys, json
D0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D0, '..', 'section-817'))
import mpmath as mp
from cdarw817 import Pair
mp.mp.dps = 30
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
class PairK(Pair):   # as lab1243
    def parts(s, r, E, L):
        q = s.sq_of(r, E, L); vt = s.e_rs(r, q, L)[1]; F = s.F(q + vt ** 2); v = mp.sqrt(q) if q > 0 else mp.mpf(0)
        return F * v, (F - 4 * s.A(r)) * v, r * F * vt, (1 / v if q > 0 else mp.mpf(0))
    def acts(s, E, L):
        r1, r2 = s.turning(E, L)
        jk = mp.quad(lambda r: s.parts(r, E, L)[0], [r1, r2]) / mp.pi; jc = mp.quad(lambda r: s.parts(r, E, L)[1], [r1, r2]) / mp.pi
        tt = mp.quad(lambda r: s.parts(r, E, L)[3], [r1, r2]); lk = mp.quad(lambda r: s.parts(r, E, L)[2] * s.parts(r, E, L)[3], [r1, r2]) / tt
        return jk, jc, lk
def level(p, Jr, L):   # as kap1241
    Jr, L = mp.mpf(Jr), mp.mpf(L); n = Jr + L; E0 = p.M * p.c ** 2 - p.mu / (2 * n ** 2); d = p.mu / (2 * n ** 2) * mp.mpf('1e-3')
    return mp.findroot(lambda E: p.Jr(E, L) - Jr, (E0 - d, E0 + d), tol=mp.mpf(10) ** -24)
def tgt(Cv, Jr, L, mu=mp.mpf(.5), M=mp.mpf(2)):
    a = 1 / mp.mpf(Cv); f = (1 + a ** 2 / (Jr + mp.sqrt(mp.mpf(L) ** 2 - a ** 2)) ** 2) ** mp.mpf(-.5); n = mp.mpf(Jr) + L
    return mu * Cv ** 2 * (f - 1) + mu / (2 * n ** 2) - mu ** 2 / (2 * M) * (f - 1) ** 2 * Cv ** 2
Jr0, L0, n = mp.mpf(.5), mp.mpf(1.5), mp.mpf(2)
# V0: no Darwin term, equal masses, 2P: closed form
c = mp.mpf(137); p0 = Pair(1, 1, -1, 137, dar=0); E = level(p0, Jr0, L0)
Ec = 2 * c ** 2 / mp.sqrt(1 + 1 / (4 * c ** 2 * (Jr0 + mp.sqrt(L0 ** 2 - 1 / (4 * c ** 2))) ** 2)); v0 = abs((E - Ec) / (Ec - 2 * c ** 2))
P(f'V0 (bez Darwina, wzor zamkniety, 2P): wzgl. {mp.nstr(v0, 3)} -> {"TAK" if v0 < 1e-15 else "NIE"}')
R = {}
for Cv in (137, 274):
    p = Pair(1, 1, -1, Cv, dar=1); E = level(p, Jr0, L0); T = tgt(Cv, Jr0, L0); q = (E - p.M * p.c ** 2 + p.mu / (2 * n ** 2) - T) / T; R[f'kD{Cv}'] = float(q * Cv ** 2)
    P(f'  2P C {Cv}: kanoniczne J_r = 1/2, L = 3/2: q {mp.nstr(q, 6)}, kappa_D,kan {R[f"kD{Cv}"]:+.6f}')
Cv = 137; p = PairK(1, 1, -1, Cv, dar=1)
def F(E, L): jk, jc, lk = p.acts(E, L); return [jk - Jr0, jc + L - n]
E0 = p.M * p.c ** 2 - p.mu / (2 * n ** 2); E, L = mp.findroot(F, (E0, L0), tol=mp.mpf(10) ** -22)
jk, jc, lk = p.acts(E, L); T = tgt(Cv, Jr0, L0); q = (E - p.M * p.c ** 2 + p.mu / (2 * n ** 2) - T) / T; R['kL137'] = float(q * Cv ** 2); R['Lkin137'] = float(lk - L0)
P(f'  2P C 137: etykiety toru (J = 2 kan., J_r mech. = 1/2): L_can - 3/2 {mp.nstr(L - L0, 5)}, J_r,can - J_r,kin {mp.nstr(jc - jk, 5)}, <L_kin> - 3/2 {mp.nstr(lk - L0, 5)}; q {mp.nstr(q, 6)}, kappa_lab {R["kL137"]:+.6f}')
R['dpred'] = R['kD137'] - R['kL137']; P(f'  przewidywanie Delta kappa (kan. - mech. zegar chi) = kappa_D,kan - kappa_lab = {R["dpred"]:+.5f}')
P('kanaly: bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(D0, 'out', 'dar1248.txt'), 'w').write('\n'.join(OUT) + '\n'); json.dump(R, open(os.path.join(D0, 'out', 'dar1248.json'), 'w'), indent=1)
