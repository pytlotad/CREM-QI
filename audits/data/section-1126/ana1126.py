# Audit 1126: rules H1126z, m, s, d (prereg1126.txt).  RUNS=<out/runs> A24=<unpacked runs of 1124> python3 -B ana1126.py
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; A24 = os.environ['A24']; pr = lambda t: print(t, flush=True); MHZ = 4.135667696e-3; R = {}; ok = True
for ch in ('F0', 'F1'):
    for nm in ('C1P', 'C1M', 'S2P'):
        path = os.path.join(RUNS, f'{nm}_{ch}.txt'); c = cols(path); ok &= c['ok']; r = rd(path, 1., 1); u = c['t'] > 1e4; T = np.diff(c['t']).mean()
        X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]; dm = float(np.mean(((c['dpr'][u] + .5) % 1) - .5)); sl = float(np.mean(np.sin(c['thch'][u])))
        R[nm, ch] = dict(ok=c['ok'], hold=abs(X[4] - X[2]) <= 3e-4, dm=dm, D=av(r, 'D', 2e4, 5e4))
        pr(f"{nm} {ch}: ok {c['ok']}; x w oknach 1e4: " + ' '.join(f"{v:+.2e}" for v in X) + f"; dpr (mod 1, srodek 0) {dm:+.4f}; <dpr> {c['dpr'][u].mean():+.4f}; <sin thch> {sl:+.3f};"
           f" momenty psi {c['Np'][u].mean() / T:+.2e} chi {c['Nch'][u].mean() / T:+.2e} promien. {c['NL'][u].mean() / T:+.2e}")
    dn = av(rd(os.path.join(A24, f'N_{ch}.txt'), 1., 1), 'D', 2e4, 5e4); R['dd', ch] = R['S2P', ch]['D'] - dn
    pr(f"{ch}: D(2S jako L 1, MS2 +1/2) - D(2P1/2, bieg N 1124) = {R['dd', ch]:+.3f} MHz = {R['dd', ch] * MHZ:+.4f} ueV"
       + (f" = {29979.2458 / abs(R['dd', ch]):.4f} cm" if R['dd', ch] else '') + "; dla skali: Lamb 2S1/2 - 2P1/2 zmierzony 1057,8298(32) MHz (Bezginov i in. 2019)")
C = ('F0', 'F1'); H = {}
H['z'] = all(R['C1P', c]['ok'] and R['C1P', c]['hold'] and abs(R['C1P', c]['dm']) <= .05 for c in C)
H['m'] = all(R['C1M', c]['ok'] and R['C1M', c]['hold'] and abs(R['C1M', c]['dm']) <= .05 for c in C)
H['s'] = all(R['S2P', c]['ok'] and R['S2P', c]['hold'] and abs(R['S2P', c]['dm']) <= .05 for c in C)
H['d'] = all(abs(R['dd', c]) <= 10 for c in C)
pr(f"wszystkie biegi bez STOP i z END: {ok}")
for q in 'zmsd': pr(f"H1126{q}: {'TAK' if H[q] else 'NIE'}")
