# Audit 1176: 2P1/2 residual at M1 = 50 with XRET 0 against 1168 (XRET 1).  Reading and residual exactly as ana1168 (r' = D - lev - pr - BG).
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
def P(t): OUT.append(t); print(t, flush=True)
M1, G1 = 50.0, 2.00233184123; MT = M1 + 1; mu = M1 / MT
ES = lambda Jr, L: mpf(mu) * 137 ** 2 * ((1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5)
def PR(n, L, m1): return HA * mu ** 2 / (n ** 3 * L ** 2 * C ** 2) * m1 * ((G1 / 2 - .5) / MT + (G1 / 2) * M1 / MT) / M1
lev = float(ES(1, 1) + mpf(mu) / 8) * HA; BG = float(-mpf(mu) ** 2 / (2 * MT) * (fr(1, 1) - 1) ** 2 * 137 ** 2) * HA
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6); MHZ = 4.135667696e-3
REF = {'F0': (-0.4668, 0.0203), 'F1': (-0.5670, 0.0246)}   # 1168 r'_N, std of 7 windows
res = {}
for F in ('F0', 'F1'):
    path = os.path.join(DD, 'out', 'runs', 'XN_' + F + '.txt'); R = rd(path, 1., 1)
    x = av(R, 'x', *LW); rp = av(R, 'D', *LW) - lev - R['pr'] - BG; w = [av(R, 'D', *ww) - lev - R['pr'] - BG for ww in W7]; sd = float(np.std(w, ddof=1))
    res[F] = dict(ok=R['ok'], x=x, rp=rp, sd=sd)
    P(f"XN_{F} (XRET 0): ok {R['ok']} x {x:+.2e}; r'_N {rp:+.4f} MHz ({rp * MHZ:+.3e} ueV); okna " + ' '.join(f'{v:+.4f}' for v in w) + f"; std {sd:.4f}; 1168 (XRET 1) {REF[F][0]:+.4f} (std {REF[F][1]:.4f}); roznica {rp - REF[F][0]:+.4f} MHz")
h = all(v['ok'] and abs(v['x']) <= 1e-4 for v in res.values())
m0 = np.mean([v['rp'] for v in res.values()]); m1 = np.mean([REF[F][0] for F in res]); d = m0 - m1
sig = math.sqrt(sum((res[F]['sd'] ** 2 + REF[F][1] ** 2) / 7 for F in res)) / 2
fp0, fp1 = res['F1']['rp'] - res['F0']['rp'], REF['F1'][0] - REF['F0'][0]
cls = 'XRET niesie reszte' if abs(m0) <= 0.3 * abs(m1) else ('XRET bez wplywu' if abs(d) <= 3 * sig else 'czesciowo')
P(f"srednia F: XRET 0 {m0:+.4f}, XRET 1 {m1:+.4f}, roznica {d:+.4f} MHz ({d * MHZ:+.3e} ueV), blad roznicy {sig:.4f}; czesc F (F1 - F0): {fp0:+.4f} wobec {fp1:+.4f}")
P(f"H1176h: {'TAK' if h else 'NIE'}"); P(f"H1176x: {cls}")
open(os.path.join(DD, 'out', 'ana1176.txt'), 'w').write('\n'.join(OUT) + '\n')
