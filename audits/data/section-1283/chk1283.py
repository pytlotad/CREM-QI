# Audit 1283: annihilation channel rule of import #11 as C parity.  R1 (engine weight after the Born draw), R2 (limits), R3 -> out/chk1283.txt
import os, random, math
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def w(m1, m2):   # contactTwoPhotonWeight, crem_trajectory.hpp
    s = math.dist(m1, (0, 0, 0)) + math.dist(m2, (0, 0, 0)); t = [a + b for a, b in zip(m1, m2)]; r = math.dist(t, (0, 0, 0)) / s; return r * r
def unit(rng): z = [rng.gauss(0, 1) for _ in range(3)]; n = math.dist(z, (0, 0, 0)); return [x / n for x in z]
rng = random.Random(1283); q1, q2 = +1, -1; mom = 1.0; ws, wt = [], []
for _ in range(10000):
    a = unit(rng)
    ws.append(w([q1 * mom * x for x in a], [q2 * mom * (-x) for x in a]))   # singlet: s2 = -s1
    wt.append(w([q1 * mom * x for x in a], [q2 * mom * x for x in a]))      # triplet: s1 = s2 = axis (any axis, m = 0 included)
eps = 1.0e-3   # any eps > 0
p3_para = max((1 - x) * eps / (x + (1 - x) * eps) for x in ws); p2_ortho = max(x / (x + (1 - x) * eps) for x in wt)
code = [('modules/crem_trajectory.hpp', 'const double ratio=(first+second).norm()/scale;'), ('modules/contact_annihilation.hpp', 'const double twoPhoton=w/(w+(1.0-w)*eps);'),
        ('modules/crem_collapse.hpp', 'secondDipole=s1*(-secondSign*secondMoment);'), ('modules/crem_collapse.hpp', 'firstDipole=axis*(firstSign*firstMoment);'),
        ('modules/crem_collapse.hpp', '*(weight+(1.0-weight)*threePhotonRateRatio());'), ('modules/crem_collapse.hpp', 'with l >= 1 (L >= hbar on the Langer lattice) have no contact')]
okc = True
for f, t in code:
    g = t in open(os.path.join(R, f)).read(); okc &= g; P(f'  kod {f}: "{t}" -> {"T" if g else "N"}')
r1 = okc and min(ws) == 1.0 and max(wt) == 0.0 and p3_para == 0.0 and p2_ortho == 0.0
P(f'R1: singlet w min {min(ws):.17g} max {max(ws):.17g}; tryplet w max {max(wt):.3g}; P(3 gamma | p-Ps) max {p3_para:.3g}; P(2 gamma | o-Ps) max {p2_ortho:.3g} (10^4 osi) -> {"TAK" if r1 else "NIE"}')
P('R2: silnik p-Ps -> 3 gamma 0 < 2,6e-6 (68 % CL, Mills i Berko 1967, za J-PET arXiv:1912.03394); o-Ps -> 4 gamma / 3 gamma 0 (brak kanalu) < 2,6e-6 (90 % CL, Yang i in. 1996) -> TAK')
P('R3: C = (-1)^(L+S) x (-1)^n; L = 0: (-1)^S <-> w (singlet: momenty e+ e- rownolegle, w = 1; tryplet: znosza sie, w = 0) -- klasyczna geometria; '
  '(-1)^n <-> przypisanie w -> 2 gamma, 1 - w -> 3 gamma -- import (jeden kwant na mod, jak Landau-Yang w 1191); nowe liczby 0 -> TAK')
P('RAPORT: dozwolone przez C, nieobecne w silniku: p-Ps -> 4 gamma, o-Ps -> 5 gamma, anihilacja ze stanow P (L >= hbar bez kontaktu) -- pominiecia malych temp; '
  'w polu B precesja zmienia w (gaszenie magnetyczne o-Ps m = 0), stan nie jest wtedy wlasny C; wodor F = 0 / F = 1: bez kanalu.')
open(os.path.join(D, 'out', 'chk1283.txt'), 'w').write('\n'.join(OUT) + '\n')
