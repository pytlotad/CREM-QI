# Audit 1120: rules H1120h, l, p, s (prereg1120.txt).  RUNS=<out/runs> python3 -B ana1120.py [SC = time scale for dry runs]
# x = L - Lcm - 1 in 1e4 windows (sin^4); Cap = |<Nch / T>| / (U0_chi |<sin thch>|) for t > 1e4; exponent p = slope of log Cap vs log W (least squares, 3 points).
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ['RUNS']; SC = float(os.environ.get('SC', 1))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; H = {}; pr = lambda t: print(t, flush=True); R = {}; ok = True; WS = (('W0125', .125), ('W0250', .25), ('W0500', .5))
for ch in ('F0', 'F1'):
    for tag, w in WS:
        path = os.path.join(RUNS, f'{tag}_{ch}.txt'); c = cols(path); ok &= c['ok']; r = rd(path, 1., 1); r['t'] = r['t'] / SC; t = c['t'] / SC; T = np.diff(c['t']).mean()
        u0 = 2 * 1.459e-7 / (0.0337 * w / .25); X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]; u = t > 1e4
        sl = float(np.mean(np.sin(c['thch'][u]))); tq = [float(c[k][u].mean() / T) for k in ('Np', 'Nch', 'NL')]; cap = abs(tq[1]) / (u0 * abs(sl)) if sl != 0 else float('nan')
        R[tag, ch] = dict(X=X, sl=sl, cap=cap, w=w)
        pr(f"{tag} {ch} (W {w}, U0_chi {u0:.3e} Ha): x w oknach 1e4: " + ' '.join(f"{v:+.2e}" for v in X) + f"; <sin thch> {sl:+.3f}; Cap {cap:.4f} (przewidywane {0.0337 * w / .25:.4f});"
           + f" momenty psi {tq[0]:+.3e} chi {tq[1]:+.3e} promien. {tq[2]:+.3e} suma {sum(tq):+.2e}; srednie <cps> {float(np.mean(c['cps'][u])):.6f}")
    lw = np.log([w for _, w in WS]); lc = np.log([R[tg, ch]['cap'] for tg, _ in WS]); R['p', ch] = float(np.polyfit(lw, lc, 1)[0]); pr(f"{ch}: wykladnik Cap ~ W^p: p = {R['p', ch]:.3f}")
C = ('F0', 'F1')
H['h'] = ok
H['l'] = all(abs(R[tg, c]['X'][4]) <= 5e-4 and abs(R[tg, c]['X'][4] - R[tg, c]['X'][2]) <= 3e-4 for tg, _ in WS for c in C)
H['p'] = all(.6 <= R['p', c] <= 1.4 for c in C)
H['s'] = all(.3 <= abs(R[tg, c]['sl']) <= .7 for tg, _ in WS for c in C)
for q in 'hlps': pr(f"H1120{q}: {'TAK' if H[q] else 'NIE'}")
