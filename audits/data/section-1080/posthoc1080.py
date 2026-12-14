# Audit 1080 post hoc (not pre-registered): common value of R_a, ratio to mu/C^4, the n 2 circular outlier, level differences within n.
import os, math, numpy as np
D1080 = os.path.dirname(os.path.abspath(__file__)); s_ = open(os.path.join(D1080, 'ana1080.py')).read(); s_ = s_[:s_.index("OR = ((3")]
__file__ = os.path.join(D1080, 'ana1080.py'); exec(s_); D = D1080; O = os.path.join(D, 'out', 'runs')
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0)); R = {}
for n, L in OR:
    for p in 'AB':
        lines = open(os.path.join(O, f'{p}_n{n}_L{int(2 * L)}.txt')).read().splitlines(); R[(n, L, p)] = levc(lines, 'EJa')
        h, c, st = load(lines); R[(n, L, p)].update(Lw=c['L'][-50:].mean(), e=math.sqrt(max(0, 1 - (c['L'][-50:].mean() / n) ** 2)), rr=(c['rmax'][-50:] / c['rmin'][-50:]).mean())
a = R[(3, 3.0, 'A')]; q = MHZ(a['mu'] / a['C'] ** 4)
v = np.array([MHZ(R[(n, L, 'B')]['R']) for n, L in OR]); m6 = np.delete(v, 4)
pr(f"  H/2: srednia 7 {v.mean():+.3f} MHz, bez n 2 kolowej {m6.mean():+.3f} +- {m6.std(ddof=1):.3f} MHz = {m6.mean() / q:.4f} mu/C^4 ({MZ2E(m6.mean()):+.4f} ueV)")
for n, L in OR: r = R[(n, L, 'B')]; pr(f"  n {n} L {L}: L okna konc. {r['Lw']:.6f} | rmax/rmin {r['rr']:.4f} | R_a/(mu/C^4) {MHZ(r['R']) / q:.4f}")
pr('  roznice poziomow w obrebie n (H/2, R_a): ' + ' | '.join(f"n {n} L {L} - L {n}.0 {MHZ(R[(n, L, 'B')]['R'] - R[(n, float(n), 'B')]['R']):+.3f}" for n, L in OR if L < n))
