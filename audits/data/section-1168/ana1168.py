# Audit 1168: rules H1168h, s, p, n, f (prereg1168.txt).  Fictitious pair M1 = 50, G1 = g_mu; per-level residuals as ana1167, minus the Barker-Glover recoil level term as posthoc1167.
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
pr = lambda t: print(t, flush=True); RUNS = RUNS0
def P(t): OUT.append(t); pr(t)
M1, G1 = float(os.environ.get('M1X', 50.0)), 2.00233184123; MT = M1 + 1; mu = M1 / MT
ES = lambda Jr, L: mpf(mu) * 137 ** 2 * ((1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5)
DIR = {2: float(ES(0, 2) - ES(1, 1)) * HA}
AE = lambda n, L, s: HA * s * a_e * mu / (n ** 3 * C ** 2 * L * (L - s))
def PR(n, L, m1): return HA * mu ** 2 / (n ** 3 * L ** 2 * C ** 2) * m1 * ((G1 / 2 - .5) / MT + (G1 / 2) * M1 / MT) / M1
lev = {'P': float(ES(0, 2) + mpf(mu) / 8) * HA, 'N': float(ES(1, 1) + mpf(mu) / 8) * HA}
BG = {'P': float(-mpf(mu) ** 2 / (2 * MT) * (fr(0, 2) - 1) ** 2 * 137 ** 2) * HA, 'N': float(-mpf(mu) ** 2 / (2 * MT) * (fr(1, 1) - 1) ** 2 * 137 ** 2) * HA}
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6); MHZ = 4.135667696e-3
P(f"para X: M1 {M1} G1 {G1} mu {mu:.15f} 1-mu {1 - mu:.6e}; BG P {BG['P']:+.4f} N {BG['N']:+.4f} MHz; runs {RUNS}")
okh = oks = True; q = {}; S = {}; MOD = {}
for c in ('F0', 'F1'):
    R = {'P': rd(os.path.join(RUNS, 'XP_' + c + '.txt'), 2., 1), 'N': rd(os.path.join(RUNS, 'XN_' + c + '.txt'), 1., 1)}
    for g in 'PN':
        x = av(R[g], 'x', *LW); okh &= R[g]['ok'] and abs(x) <= 1e-4
        wr = [av(R[g], 'D', *w) - lev[g] - R[g]['pr'] - BG[g] for w in W7]; sd = float(np.std(wr, ddof=1)); oks &= sd <= .03
        q[g, c] = av(R[g], 'D', *LW) - lev[g] - R[g]['pr'] - BG[g]
        P(f"{c} {g}: ok {R[g]['ok']} x {x:+.2e}; r - BG {q[g, c]:+.4f} MHz; okna " + ' '.join(f'{v:+.4f}' for v in wr) + f"; std {sd:.4f}")
    L = av(R['P'], 'D', *LW) - av(R['N'], 'D', *LW) - DIR[2] - R['P']['pr'] + R['N']['pr']
    mod = DIR[2] + AE(2, 2., .5) - AE(2, 1., -.5) + R['P']['pr'] - R['N']['pr']; S[c] = mod + L; MOD[c] = mod
    P(f"{c}: linia {S[c]:.4f} MHz = {29979.2458 / S[c]:.6f} cm = {S[c] * EV:.6f} ueV; model {mod:.4f}; reszta {L:+.4f} MHz = {L * MHZ:+.2e} ueV")
rp = (q['P', 'F0'] + q['P', 'F1']) / 2; rn = (q['N', 'F0'] + q['N', 'F1']) / 2; sn = q['N', 'F1'] - q['N', 'F0']
P(f"srednia F: 2P3/2 r - BG {rp:+.4f} MHz ({rp * MHZ:+.2e} ueV); 2P1/2 r - BG {rn:+.4f} MHz ({rn * MHZ:+.2e} ueV); roznica F1-F0 2P1/2 {sn:+.4f} MHz")
P(f"przewidywania 2P1/2: pot -0.500, lin -0.561, prop -0.574 (H1168n); roznica F -0.0992 (H1168f)")
okp = abs(rp) <= .005 and all(abs(q['P', c]) <= .01 for c in ('F0', 'F1'))
n = 'pot' if abs(rn + .500) <= .03 else 'lin' if -.604 <= rn <= -.531 else 'zadne'
okf = -.129 <= sn <= -.069
P(f"H1168h: {'TAK' if okh else 'NIE'}"); P(f"H1168s: {'TAK' if oks else 'NIE'}"); P(f"H1168p: {'TAK' if okp else 'NIE'}"); P(f"H1168n: {n}"); P(f"H1168f: {'TAK' if okf else 'NIE'}")
if RUNS0 == os.path.join(DD, 'out', 'runs'): open(os.path.join(DD, 'out', 'ana1168.txt'), 'w').write('\n'.join(OUT) + '\n')
