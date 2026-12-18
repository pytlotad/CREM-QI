# Audit 1130: source of the n = 3 residual (1129) in the reading: centre-of-mass correction baseline (cycles 2..21 vs cycles with t in [1e4, 2e4]),
# and windows 1-3e4 vs 3-5e4.  A24 / A26 / A29 = unpacked runs of 1124 / 1126 / 1129.  Rules H1130b, s, c (prereg1130.txt).
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
A = {k: os.environ[k] for k in ('A24', 'A26', 'A29')}; pr = lambda t: print(t, flush=True); M1 = 1836.15267343
def rdn(path, n, L0, late):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = ((c['t'] >= 1e4) & (c['t'] <= 2e4)) if late else slice(2, 22); k = mu / n ** 3
    dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), pr=PR(n, L0, c['m1']))
fine = lambda n, Jr, L: HA * float(ES(Jr, L) + mpf(mu) / (2 * n * n)); rec = lambda n: -HA * mu ** 2 / (M1 + 1) / (8 * n ** 4 * 137 ** 2)
def res(d, nm, n, L, late, w=(2e4, 5e4)):
    v = [av(r, 'D', *w) - fine(n, n - L, L) - r['pr'] for r in (rdn(os.path.join(d, f'{nm}_{c}.txt'), n, L, late) for c in ('F0', 'F1'))]; return sum(v) / 2 - rec(n)
S3 = (('T3S', 1., '3S1/2 L1'), ('T3P1', 1., '3P1/2 L1'), ('T3P3', 2., '3P3/2 L2'), ('T3D3', 2., '3D3/2 L2'), ('T3D5', 3., '3D5/2 L3'))
H = {'b': True, 's': True, 'c': True}
for nm, L, lab in S3:
    r0, r1 = res(A['A29'], nm, 3, L, 0), res(A['A29'], nm, 3, L, 1); wa, wb = res(A['A29'], nm, 3, L, 1, (1e4, 3e4)), res(A['A29'], nm, 3, L, 1, (3e4, 5e4))
    H['b'] &= abs(r1) <= .1
    if L == 2: H['s'] &= abs(r1 - r0) <= .02
    pr(f"{lab}: reszta po odrzucie, baza obiegi 2-21: {r0:+.3f} MHz; baza t 1-2e4: {r1:+.3f} MHz (zmiana {r1 - r0:+.3f}); okna 1-3e4 / 3-5e4 (baza poz.): {wa:+.3f} / {wb:+.3f}")
for lab, d, nm, n, L in (('2P1/2 (1124 N)', 'A24', 'N', 2, 1.), ('1S L1 (1126 C1P)', 'A26', 'C1P', 1, 1.), ('2S L1 (1126 S2P)', 'A26', 'S2P', 2, 1.)):
    r0, r1 = res(A[d], nm, n, L, 0), res(A[d], nm, n, L, 1); H['c'] &= abs(r1 - r0) <= .05
    pr(f"kontrola {lab}: baza obiegi 2-21 {r0:+.3f}, baza t 1-2e4 {r1:+.3f} MHz (zmiana {r1 - r0:+.3f})")
for q in 'bsc': pr(f"H1130{q}: {'TAK' if H[q] else 'NIE'}")
