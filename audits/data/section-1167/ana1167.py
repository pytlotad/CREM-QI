# Audit 1167: rules H1167d, g (prereg1167.txt).  Per-level residuals r_P, r_N of track 1116 (reading 1112 as ana1166) for hydrogen (1157 runs, out/h) and muonium (1166 N + 1164 P, out/m).
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; pr = lambda t: print(t, flush=True)
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
pr = lambda t: print(t, flush=True)
def P(t): OUT.append(t); pr(t)
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6)
PAIRS = {'H': (1836.15267343, 5.5856946893, os.path.join(DD, 'out', 'h', 'runs'), '', (.0158, .0224)),
         'Mu': (206.768282702, 2.00233184123, os.path.join(DD, 'out', 'm', 'runs'), 'M', (.1257, .1530))}
RES = {}; okd = True
for pair, (m1_, g1_, runs, pfx, ref) in PAIRS.items():
    M1, G1 = m1_, g1_; mu = M1 / (M1 + 1)
    ES = lambda Jr, L: mpf(mu) * 137 ** 2 * ((1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
    DIR = {2: float(ES(0, 2) - ES(1, 1)) * HA}
    def PR(n, L, m1): MT = M1 + 1; return HA * mu ** 2 / (n ** 3 * L ** 2 * C ** 2) * m1 * ((G1 / 2 - .5) / MT + (G1 / 2) * M1 / MT) / M1
    lev = {'P': float(ES(0, 2) + mpf(mu) / 8) * HA, 'N': float(ES(1, 1) + mpf(mu) / 8) * HA}
    P(f"== {pair}: M1 {M1} G1 {G1} mu {mu:.15f} 1-mu {1 - mu:.6e}; model poziomu HA(ES + mu/8): P {lev['P']:+.4f} N {lev['N']:+.4f} MHz")
    for c, i in (('F0', 0), ('F1', 1)):
        R = {'P': rd(os.path.join(runs, pfx + 'P_' + c + '.txt'), 2., 1), 'N': rd(os.path.join(runs, pfx + 'N_' + c + '.txt'), 1., 1)}
        r = {g: av(R[g], 'D', *LW) - lev[g] - R[g]['pr'] for g in 'PN'}
        L = av(R['P'], 'D', *LW) - av(R['N'], 'D', *LW) - DIR[2] - R['P']['pr'] + R['N']['pr']
        d1 = abs(r['P'] - r['N'] - L); d2 = abs(L - ref[i]); okd &= d1 <= 1e-6 and d2 <= 1e-4 and R['P']['ok'] and R['N']['ok']
        RES[pair, c] = dict(r=r, L=L, pr=(R['P']['pr'], R['N']['pr']))
        P(f"{pair} {c}: r_P {r['P']:+.4f}  r_N {r['N']:+.4f}  L {L:+.4f} (ref {ref[i]:+.4f}; |rP-rN-L| {d1:.1e}); pr P {R['P']['pr']:+.4f} N {R['N']['pr']:+.4f}")
        for g in 'PN': P(f"   okna r_{g}: " + ' '.join(f"{av(R[g], 'D', *w) - lev[g] - R[g]['pr']:+.4f}" for w in W7))
    RES[pair, 'mu'] = mu
rb = {(pp, g): (RES[pp, 'F0']['r'][g] + RES[pp, 'F1']['r'][g]) / 2 for pp in PAIRS for g in 'PN'}
e = {g: rb['Mu', g] - rb['H', g] for g in 'PN'}; Dl = e['P'] - e['N']
P(f"srednia F: H r_P {rb['H','P']:+.4f} r_N {rb['H','N']:+.4f} | Mu r_P {rb['Mu','P']:+.4f} r_N {rb['Mu','N']:+.4f}")
P(f"nadwyzka mionu: e_P {e['P']:+.4f}  e_N {e['N']:+.4f}  Delta = e_P - e_N {Dl:+.4f} MHz = {Dl * 4.135667696e-3:+.2e} ueV")
g = 'P' if abs(e['P']) >= 2 * abs(e['N']) else 'N' if abs(e['N']) >= 2 * abs(e['P']) else 'oba'
LH = (RES['H', 'F0']['L'] + RES['H', 'F1']['L']) / 2; LM = (RES['Mu', 'F0']['L'] + RES['Mu', 'F1']['L']) / 2
sH = RES['H', 'F1']['L'] - RES['H', 'F0']['L']; sM = RES['Mu', 'F1']['L'] - RES['Mu', 'F0']['L']
fs = lambda pp: (RES[pp, 'F1']['pr'][0] - RES[pp, 'F1']['pr'][1]) - (RES[pp, 'F0']['pr'][0] - RES[pp, 'F0']['pr'][1])
P(f"raport: L srednia F Mu/H {LM / LH:.3f}; (1-mu) Mu/H {(1 - RES['Mu','mu']) / (1 - RES['H','mu']):.3f}; roznica F1-F0 Mu/H {sM / sH:.3f}; rozszczepienie F modelu (pr) Mu/H {fs('Mu') / fs('H'):.3f}")
P(f"raport: r_g Mu/H: P {rb['Mu','P'] / rb['H','P']:.3f}, N {rb['Mu','N'] / rb['H','N']:.3f}")
P(f"H1167d: {'TAK' if okd else 'NIE'}"); P(f"H1167g: {g}")
open(os.path.join(DD, 'out', 'ana1167.txt'), 'w').write('\n'.join(OUT) + '\n')
