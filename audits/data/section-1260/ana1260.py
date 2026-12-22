# Audit 1260: phase of the new bound orbit at capture (experiment 5) -- rules of prereg1260.txt.
import os, math, numpy as np
from scipy import stats
H0 = os.path.dirname(os.path.abspath(__file__)); S = '/tmp/claude-1000/s/069245006898/scratchpad/s1260/reg'; OUT = []
def P(t): OUT.append(t); print(t, flush=True)
f = all(open(os.path.join(S, 'F_old', x), 'rb').read() == open(os.path.join(S, 'F_new', x), 'rb').read() for x in ('out.txt', 'err.txt'))
P(f"H1260f (F stary = nowy bajtowo, stdout i stderr): {'TAK' if f else 'NIE'}; rc A {open(os.path.join(S, 'A', 'rc.txt')).read().strip()}")
rows = []
for l in open(os.path.join(S, 'A', 'err.txt')):
    if l.startswith('CAPTURE1260 '):
        p = l.split(); d = {p[i]: p[i + 1] for i in range(1, len(p) - 1, 2)}; rows.append(d)
N = len(rows); P(f'H1260n (>= 30 linii): {N} -> {"TAK" if N >= 30 else "NIE"}')
U = np.array([float(d['U']) for d in rows]); ok = np.isfinite(U)
P(f'niezwiazane / NaN: {int((~ok).sum())}')
Uf = U[ok]; h = bool(len(Uf)) and bool(np.all((Uf >= -1e-9) & (Uf <= .5 + 1e-9)))
P(f'H1260h (GLOWNA: wszystkie U w [0; 0,5]): {"TAK" if h else "NIE"}; min {Uf.min():.6f}, max {Uf.max():.6f}, poza {int(((Uf < -1e-9) | (Uf > .5 + 1e-9)).sum())}')
pu = stats.kstest(Uf, 'uniform').pvalue; P(f'H1260u (KS wobec jednostajnego p < 0,01): p {pu:.3g} -> {"TAK" if pu < .01 else "NIE"}')
P('decyle U: ' + ' '.join(f'{q:.4f}' for q in np.percentile(Uf, np.arange(10, 100, 10))))
th = -np.log(np.where(Uf > 0, Uf, 1.0)); P(f'theta0 = -ln U: min {th.min():.4f} (ln 2 = 0,6931), mediana {np.median(th):.4f}')
from collections import Counter
c = Counter((d['n'], d['l']) for d in rows); P('(n, l): ' + ', '.join(f'{k[0]},{k[1]}: {v}' for k, v in sorted(c.items(), key=lambda x: (int(x[0][0]), int(x[0][1])))))
cm = np.array([float(d['cmu']) for d in rows])[ok]
for nm, m in (('cmu < 0', cm < 0), ('cmu > 0', cm > 0)):
    if m.any(): P(f'raport {nm}: N {int(m.sum())}, U max {Uf[m].max():.4f}, mediana {np.median(Uf[m]):.4f}')
P('kanaly: Ps; p-Ps / o-Ps tylko raportem wg znaku cmu; regula h od spinu nie zalezy')
open(os.path.join(H0, 'out', 'ana1260.txt'), 'w').write('\n'.join(OUT) + '\n')
