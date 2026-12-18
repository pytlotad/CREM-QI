# Audit 1132: rules H1132h, k (prereg1132.txt) on local1132 runs.  RUNS=<out/runs> python3 -B ana1132.py
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; pr = lambda t: print(t, flush=True); M1 = 1836.15267343
fine = lambda n, Jr, L: HA * float(ES(Jr, L) + mpf(mu) / (2 * n * n)); rec = lambda n: -HA * mu ** 2 / (M1 + 1) / (8 * n ** 4 * 137 ** 2)
H = {'h': True, 'k': True}
for nm, n, L, lab, pred in (('L1S', 1, .5, '1S Langer L 1/2, CHISP 0', 0), ('L2S', 2, .5, '2S Langer L 1/2, CHISP 0', 1), ('L2PM', 2, 1.5, '2P Langer L 3/2, MS2 -1/2, CHISP 0', 0),
                            ('L2PP', 2, 1.5, '2P Langer L 3/2, MS2 +1/2, CHISP 0', 0), ('K2PM', 2, 1.5, 'kontrola 2P Langer L 3/2, MS2 -1/2, CHISP 1', None)):
    dv = []
    for ch in ('F0', 'F1'):
        path = os.path.join(RUNS, f'{nm}_{ch}.txt'); c = cols(path); r = rd(path, L, 1); u = c['t'] > 1e4; T = np.diff(c['t']).mean()
        X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]; dm = float(np.mean(((c['dpr'][u] + .5) % 1) - .5)); dmean = float(c['dpr'][u].mean())
        hold = c['ok'] and abs(X[4] - X[2]) <= 3e-4
        if pred is not None: H['h'] &= hold and abs(dm) <= .05
        else: H['k'] &= abs(abs(dm) - .5) <= .05
        if n == 2: dv.append(av(r, 'D', 2e4, 5e4) - fine(2, 2 - L, L) - r['pr'] - rec(2))
        pr(f"{lab} {ch}: ok {c['ok']}; x " + ' '.join(f"{v:+.2e}" for v in X) + f"; trzyma {hold}; dpr mod 1 {dm:+.4f}, <dpr> {dmean:+.4f}" + (f" (przewidywane n_r = {pred})" if pred is not None else '')
           + f"; <sin thch> {np.mean(np.sin(c['thch'][u])):+.3f}; momenty psi {c['Np'][u].mean() / T:+.2e} chi {c['Nch'][u].mean() / T:+.2e} promien. {c['NL'][u].mean() / T:+.2e}")
    if dv: pr(f"   {lab}: poziom - [Sommerfeld(L = 3/2 lub 1/2) + PR + odrzut], srednia kanalow {sum(dv) / 2:+.3f} MHz (sam raport)")
for q in 'hk': pr(f"H1132{q}: {'TAK' if H[q] else 'NIE'}")
