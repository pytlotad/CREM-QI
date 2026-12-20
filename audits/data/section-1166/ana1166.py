# Audit 1166: rules H1166h, s, m (prereg1166.txt) = 1164 rules; muonium N from 1166 (start N0* of 1165), P from 1164 (unpacked to out/runs).  Reading as ana1158/1163 (ana1112 -> ana1097) with mu, M1, G1 of the pair.
# env RUNS = runs dir (default out/runs), PFX = run-name prefix (default M), PAIR = mu (default) or H (check on hydrogen runs).
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); PFX = os.environ.get('PFX', 'M'); PAIR = os.environ.get('PAIR', 'mu')
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = RUNS0; pr = lambda t: print(t, flush=True); OUT = []
def P(t): OUT.append(t); pr(t)
M1, G1 = (206.768282702, 2.00233184123) if PAIR == 'mu' else (1836.15267343, 5.5856946893)
mu = M1 / (M1 + 1)   # globals used by rd (k = mu / 8, D) and below
ES = lambda Jr, L: mpf(mu) * 137 ** 2 * ((1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
DIR = {2: float(ES(0, 2) - ES(1, 1)) * HA}
AE = lambda n, L, s: HA * s * a_e * mu / (n ** 3 * C ** 2 * L * (L - s))
def PR(n, L, m1): MT = M1 + 1; return HA * mu ** 2 / (n ** 3 * L ** 2 * C ** 2) * m1 * ((G1 / 2 - .5) / MT + (G1 / 2) * M1 / MT) / M1
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6); MHZ = 4.135667696e-3
ENG = 10922.0986 if PAIR == 'mu' else float('nan')   # engine without QED import (1160)
okh = oks = True; S = {}; MOD = {}
P(f"para {PAIR}: M1 {M1} G1 {G1} mu {mu:.15f}; runs {RUNS}")
for c in ('F0', 'F1'):
    R = {'P': rd(os.path.join(RUNS, PFX + 'P_' + c + '.txt'), 2., 1), 'N': rd(os.path.join(RUNS, PFX + 'N_' + c + '.txt'), 1., 1)}
    xs = {k: av(R[k], 'x', *LW) for k in 'PN'}; h = R['P']['ok'] and R['N']['ok'] and all(abs(v) <= 1e-4 for v in xs.values()); okh &= h
    ln = lambda w: av(R['P'], 'D', *w) - av(R['N'], 'D', *w) - DIR[2] - R['P']['pr'] + R['N']['pr']
    L = ln(LW); win = [ln(w) for w in W7]; sd = float(np.std(win, ddof=1)); oks &= sd <= 0.03
    mod = DIR[2] + AE(2, 2., .5) - AE(2, 1., -.5) + R['P']['pr'] - R['N']['pr']; t = mod + L; S[c] = t; MOD[c] = mod
    P(f"{c}: ok P {R['P']['ok']} N {R['N']['ok']}; srednie x P {xs['P']:+.2e} N {xs['N']:+.2e}")
    P(f"{c}: poziom P okna " + ' '.join(f"{av(R['P'], 'D', *w):+.4f}" for w in W7))
    P(f"{c}: poziom N okna " + ' '.join(f"{av(R['N'], 'D', *w):+.4f}" for w in W7))
    P(f"{c}: linia PN okna 100 tys. (bieg - model): " + ' '.join(f'{v:+.4f}' for v in win) + f"; std {sd:.4f}")
    P(f"{c}: model {mod:.4f} MHz; reszta PN (300 tys. - 1e6) {L:+.4f} MHz = {L * MHZ:+.2e} ueV")
    P(f"{c}: linia {t:.4f} MHz = {29979.2458 / t:.6f} cm = {t * EV:.6f} ueV")
tm = (S['F0'] + S['F1']) / 2; mm = (MOD['F0'] + MOD['F1']) / 2
P(f"srednia F: {tm:.4f} MHz = {29979.2458 / tm:.6f} cm = {tm * EV:.6f} ueV; model {mm:.4f}; silnik (1160) {ENG:.4f}")
P(f"  bieg - model {tm - mm:+.4f} MHz = {(tm - mm) * MHZ:+.2e} ueV; bieg - silnik {tm - ENG:+.4f} MHz = {(tm - ENG) * MHZ:+.2e} ueV")
if PAIR == 'mu': P(f"  raport: wobec pochodnej Mu-MASS 10918,2(7,4) MHz: {tm - 10918.2:+.4f} MHz, z {(tm - 10918.2) / 7.4:+.3f}")
dm, de = abs(tm - mm), abs(tm - ENG)
m = 'model' if dm <= .05 and de > .05 else 'silnik' if de <= .05 and dm > .05 else 'zadne'
P(f"H1166h: {'TAK' if okh else 'NIE'}"); P(f"H1166s: {'TAK' if oks else 'NIE'}"); P(f"H1166m: {m} (|bieg - model| {dm:.4f}, |bieg - silnik| {de:.4f})")
if PAIR == 'mu' and RUNS0 == os.path.join(DD, 'out', 'runs'): open(os.path.join(DD, 'out', 'ana1166.txt'), 'w').write('\n'.join(OUT) + '\n')
