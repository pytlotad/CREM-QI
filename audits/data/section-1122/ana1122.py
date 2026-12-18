# Audit 1122: rule H1122b (blind W 0.125 runs).  RUNS=<out/runs> CAPS=<Cap_syn(0.125)> python3 -B ana1122.py
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ['RUNS']
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; u0 = 2 * 1.459e-7 / float(os.environ['CAPS']); ok = True; good = True
for ch in ('F0', 'F1'):
    path = os.path.join(RUNS, f'W0125_{ch}.txt'.replace('W0125', 'B0250')); c = cols(path); ok &= c['ok']; r = rd(path, 1., 1); T = np.diff(c['t']).mean(); X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]
    u = c['t'] > 1e4; sl = float(np.mean(np.sin(c['thch'][u]))); nch = float(c['Nch'][u].mean() / T); cap = abs(nch) / (u0 * abs(sl))
    hold = abs(X[4]) <= 5e-4 and abs(X[4] - X[2]) <= 3e-4; good &= hold and .3 <= abs(sl) <= .7
    print(f"W 0,125 {ch} (U0_chi {u0:.4e} Ha): x w oknach 1e4: " + ' '.join(f"{v:+.2e}" for v in X) + f"; <sin thch> {sl:+.3f}; moment chi {nch:+.3e}; Cap z biegu {cap:.4f}")
print(f"H1122b: {'TAK' if ok and good else 'NIE'}")
