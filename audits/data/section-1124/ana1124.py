# Audit 1124: rules H1124s (synthesis, from out/sel1124.txt), h, k, z, p, l (blind runs).  RUNS=<out/runs> A11=<unpacked runs of 1111> python3 -B ana1124.py
# x = L - Lcm - L0 in windows of 1e4 (sin^4); hold: |x(4-5e4) - x(2-3e4)| <= 3e-4.  D (1097/1112 reading, n = 2 only) in 2e4 - 5e4.
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; A11 = os.environ['A11']; pr = lambda t: print(t, flush=True); MHZ = 4.135667696e-3
sel = [l for l in open(os.path.join(D0, 'out', 'sel1124.txt')) if l.startswith('WSTAR')][0].split(); W, U = float(sel[1]), float(sel[3])
H = {'s': .4 <= W <= .6}; pr(f"wybor: W* {W}, U0 {U:.4e} Ha")
R = {}; ok = True
for ch in ('F0', 'F1'):
    for nm, L0 in (('S1', .5), ('S1K', .5), ('S2', .5), ('N', 1.), ('P', 2.)):
        path = os.path.join(RUNS, f'{nm}_{ch}.txt'); c = cols(path); ok &= c['ok']; r = rd(path, L0, 1); T = np.diff(c['t']).mean(); u = c['t'] > 1e4
        X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]; sl = float(np.mean(np.sin(c['thch'][u]))); nch = float(c['Nch'][u].mean() / T)
        R[nm, ch] = dict(X=X, sl=sl, D=av(r, 'D', 2e4, 5e4), ok=c['ok'], hold=abs(X[4] - X[2]) <= 3e-4)
        pr(f"{nm} {ch}: ok {c['ok']}; x w oknach 1e4: " + ' '.join(f"{v:+.2e}" for v in X) + f"; <sin thch> {sl:+.3f}; moment chi {nch:+.3e}" + (f"; Cap z biegu {abs(nch) / (U * abs(sl)):.4f}" if nm != 'S1K' and sl else ''))
    n11 = rd(os.path.join(A11, 'N_' + ch + '.txt'), 1., 1); p11 = rd(os.path.join(A11, 'P_' + ch + '.txt'), 2., 1); dn, dp = av(n11, 'D', 2e4, 5e4), av(p11, 'D', 2e4, 5e4)
    R['dN', ch] = R['N', ch]['D'] - dn; R['dl', ch] = (R['P', ch]['D'] - R['N', ch]['D']) - (dp - dn)
    pr(f"{ch}: poziom 2P1/2 - N(1111) {R['dN', ch]:+.3f} MHz; poziom 2P3/2 - P(1111) {R['P', ch]['D'] - dp:+.3f} MHz; zmiana linii {R['dl', ch]:+.3f} MHz = {R['dl', ch] * MHZ:+.4f} ueV")
C = ('F0', 'F1')
H['h'] = all(R['S1', c]['ok'] and R['S1', c]['hold'] and .2 <= abs(R['S1', c]['sl']) <= .8 for c in C)
H['k'] = all(abs(R['S1K', c]['X'][4] - R['S1K', c]['X'][1]) >= 1e-2 for c in C)
H['z'] = all(R['S2', c]['ok'] and R['S2', c]['hold'] for c in C)
H['p'] = all(R['N', c]['ok'] and R['N', c]['hold'] and abs(R['dN', c]) <= 10 for c in C)
H['l'] = all(R['P', c]['ok'] and abs(R['dl', c]) <= 10 for c in C)
pr(f"wszystkie biegi bez STOP i z END: {ok}")
for q in 'shkzpl': pr(f"H1124{q}: {'TAK' if H[q] else 'NIE'}")
