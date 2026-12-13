# Audit 1069 POST HOC (after out/ana1069.txt): which state carries the deficit.  Per series (k -> 0 linear, and quadratic through 3 points):
# D - R_ref(J, L) with L = nominal Li and with L = measured Lk (R_ref of ana911 = Sommerfeld at the run's J + recoil term), in MHz.
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, 'ana1069.py')).read(); src = src[:src.index('S = {(j, ch)')]
__file__ = os.path.join(D, 'ana1069.py'); exec(src)
for j in (5, 3):
    for ch in ('F0', 'F1'):
        g = ser(j, ch); k = [r['k'] for r in g['rs']]
        a = [r['D'] - r['Rr'] for r in g['rs']]; b = [r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) for r in g['rs']]
        pr(f"{ch} j {j}/2: (D - Rref(J, Li)) per k " + ' / '.join(f'{MHZ(x):+.2f}' for x in a) + f" MHz -> k0 lin {MHZ(np.polyfit(k, a, 1)[1]):+.3f} quad {MHZ(np.polyfit(k, a, 2)[2]):+.3f}"
           f" | (D - Rref(J, Lk)) k0 lin {MHZ(np.polyfit(k, b, 1)[1]):+.3f} | Erule quad k0 {MHZ(np.polyfit(k, [r['Erule'] for r in g['rs']], 2)[2]):+.3f}")
for ch in ('F0', 'F1'):
    a5 = ser(5, ch); a3 = ser(3, ch); k = [r['k'] for r in a5['rs']]
    d = [x['Erule'] - y['Erule'] for x, y in zip(a5['rs'], a3['rs'])]
    pr(f"{ch}: Delta_rule k0 lin {MHZ(np.polyfit(k, d, 1)[1]):.3f} quad {MHZ(np.polyfit(k, d, 2)[2]):.3f} | z k 1, 2 {MHZ(2 * d[1] - d[2]):.3f} | z k 0,5, 1 {MHZ(2 * d[0] - d[1]):.3f} MHz")
# Comparison: the same per-k D - Rref in archive 1065 (n 2, L 2 circular / L 1, e 0.866), from ana1068's loader.
import tarfile
for tag, Li, nn in (('H3_P_F_H_F0_n2_L4_q10_', 2.0, 2), ('H1_P_F_H_F0_n2_L2_q10_', 1.0, 2)):
    rs = []
    with tarfile.open(os.path.join(D, '..', 'section-1065', 'runs', 'runs1065.tar.xz'), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith(tag) and b.endswith('.txt'): rs.append(meas(b, tf.extractfile(m).read().decode().splitlines(), nn, Li, {'k05': 0.5, 'k10': 1.0, 'k20': 2.0}[b[-7:-4]]))
    rs.sort(key=lambda r: r['k']); k = [r['k'] for r in rs]; a = [r['D'] - r['Rr'] for r in rs]
    pr(f"1065 {tag} L {Li}: (D - Rref) per k " + ' / '.join(f'{MHZ(x):+.2f}' for x in a) + f" MHz -> k0 lin {MHZ(np.polyfit(k, a, 1)[1]):+.3f} quad {MHZ(np.polyfit(k, a, 2)[2]):+.3f}")
