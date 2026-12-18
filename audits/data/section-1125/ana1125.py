# Audit 1125: rules H1125t, i, j, c (prereg1125.txt) on the 10 runs of 1124.  RUNS=<unpacked runs1124> python3 -B ana1125.py
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ['RUNS']
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; pr = lambda t: print(t, flush=True)
ST = {'S1': (1, .5), 'S1K': (1, .5), 'S2': (2, .5), 'N': (2, 1.), 'P': (2, 2.)}; H = dict(t=True, i=True, j=True, c=True)
for ch in ('F0', 'F1'):
    for nm, (n0, L0) in ST.items():
        path = os.path.join(RUNS, f'{nm}_{ch}.txt'); c = cols(path); ls = open(path).read().splitlines()
        ms2 = float([l for l in ls if l.startswith('# 871')][0].split(' MS2 ')[1].split()[0]); u = c['t'] > 100
        L = (c['L'] - c['Lcm'])[u]; nE = np.sqrt(-mu / (2 * c['E'][u])); Jr, nT, dpr, dth = c['Jr'][u], c['nT'][u], c['dpr'][u], c['dtheta-2pi'][u]
        spin = dpr - Jr + nT / 4; eps = spin - ms2 * (1 + dth / (2 * math.pi)); bs = Jr - (nE - L)
        f2 = float(np.mean(nT == 2)); mi = float(np.median(np.abs(eps))); mj = float(np.median(np.abs(bs)))
        e0 = (c['t'] > 100) & (c['t'] < 1000); pred = (n0 - L0 - .5 + ms2) % 1; obs = float(np.mean(dpr[e0[u]] % 1)); dc = min(abs(obs - pred), 1 - abs(obs - pred))
        H['t'] &= f2 >= .99; H['i'] &= mi <= 1e-3; H['j'] &= mj <= .01; H['c'] &= dc <= .05
        pr(f"{nm} {ch} (MS2 {ms2:+.1f}): nT=2 {f2:.4f}; <Jr> {Jr.mean():.5f} <n_E> {nE.mean():.5f} <L> {L.mean():.5f}; mediana |Jr - (n_E - L)| {mj:.2e}; <czlon spinu> {spin.mean():+.5f};"
           f" mediana |eps| {mi:.2e}; <dpr> {dpr.mean():+.5f}; dpr mod 1 (t < 1000) {obs:.3f} wobec {pred:.3f}")
pr("warunek spojnosci dpr = n - L - 1/2 + MS2 (mod 1): " + '; '.join(f"{nm} L {L}: {(n - L - .5 + m) % 1:.2f} / {(n - L - .5 - m) % 1:.2f} (MS2 +-1/2)" for nm, n, L, m in
   (('1S Langer', 1, .5, .5), ('1S L 1', 1, 1., .5), ('2S Langer', 2, .5, .5), ('2P1/2', 2, 1., .5), ('2P3/2', 2, 2., .5))) + '; bez czlonu spinu: n - L - 1/2 calkowite przy L polowkowym')
for q in 'tijc': pr(f"H1125{q}: {'TAK' if H[q] else 'NIE'}")
