# Audit 1099: model of ../../section-1096/runs/pred1096b.py (XROT 2, RCOR 0; unchanged functions) for n 2 at GAM 2.5e-4 (the runs) and 1.25e-4 (model only), couplings ~ GAM^2.
# env KIN = compiled ../../section-1096/runs/orb1096.cpp.  Control: GAM 5e-4 k 0.5 must reproduce pred1096b.json.
import os, json
D99 = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D99, '..', '..', 'section-1096', 'runs', 'pred1096b.py'); s = open(P).read(); __file__ = P
exec(s[:s.index('OUT = open(')]); OUT = open(os.path.join(D99, '..', 'out', 'pred1099.txt'), 'w'); exec(s[s.index('def pr('):s.index('A = [(3')])
A = [(2, 5e-4, .5)] + [(2, g, k) for g in (2.5e-4, 1.25e-4) for k in (.5, 1.)]; R = {}
with ThreadPoolExecutor(4) as ex: rs = list(ex.map(lock, A))
b = s.index('for a, r in zip(A, rs):'); exec(s[b:s.index('for n, g in ((3')])
for g in (2.5e-4, 1.25e-4): v = 2 * R[f'2_{g}_0.5']['tot'] - R[f'2_{g}_1.0']['tot']; R[f'2_{g}_k0'] = v; pr(f'n 2 GAM {g}: k -> 0 {v:+.3f} MHz')
o = json.load(open(os.path.join(D99, '..', '..', 'section-1096', 'out', 'pred1096b.json'))); pr(f"kontrola GAM 5e-4 k 0,5: {R['2_0.0005_0.5']['tot']:+.4f} / 1096 {o['2_0.0005_0.5']['tot']:+.4f}")
a, c, e = R['2_0.000125_k0'], R['2_0.00025_k0'], o['2_0.0005_k0']
pr(f'GAM -> 0: liniowo 2,5 / 5e-4 {2 * c - e:+.3f}; liniowo 1,25 / 2,5e-4 {2 * a - c:+.3f}; kwadratowo (1,25 / 2,5 / 5e-4) {(8 * a - 6 * c + e) / 3:+.3f} MHz')
json.dump(R, open(os.path.join(D99, '..', 'out', 'pred1099.json'), 'w'), indent=1)
