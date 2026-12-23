# Audit 1269, POST HOC (not a verdict): block means of D - T (2e4 blocks, t 2e4-2e5) of the four 2P RCAN 1 runs with the J fix -- lock oscillation
# vs the 1-2e5 reading window.  Reuses the reading of ana1269.py (code up to the run loop).
import os, numpy as np
HD = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HD, 'ana1269.py')).read(); src = src[:src.index('Dv, Dn, ok, hw')]
__file__ = os.path.join(HD, 'ana1269.py'); exec(src); D = HD
O = []
for k, fn in F.items():
    R = rdn(fn, True); t, d = R['t'], R['D']; m = [d[(t >= a) & (t < a + 2e4)].mean() - T for a in np.arange(2e4, 2e5, 2e4)]
    O.append(f'k{k}: D - T [MHz] w blokach 2e4 (t 2e4-2e5): ' + ' '.join(f'{x:+.3f}' for x in m) + f'; rozpietosc w oknie 1-2e5 {max(m[4:]) - min(m[4:]):.3f}')
O.append('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
print('\n'.join(O)); open(os.path.join(HD, 'out', 'post1269.txt'), 'w').write('\n'.join(O) + '\n')
