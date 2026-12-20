# Audit 1172: residual of the 2P1/2 level (orbit L = 1, e 0.866) in track 1116 against (1) the L offset x of the held torus and
# (2) the per-cycle force balance (work W, torque N, radial impulse I per component, audit 921 FEM columns) at three masses.
# No new runs.  Data: out/h (1157: N_F*, P_F*), out/m (1166 MN_F*, 1164 MP_F*), out/x (1168 XN_F*, XP_F*).  Writes out/ana1172.txt.
import os, math, numpy as np
from mpmath import mpf, sqrt as ms, diff as mdiff
D = DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
def P(t): OUT.append(t); print(t, flush=True)
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6); MHZ = 4.135667696e-3
PAIRS = [('H', 1836.15267343, 5.5856946893, 'h', ''), ('Mu', 206.768282702, 2.00233184123, 'm', 'M'), ('X', 50.0, 2.00233184123, 'x', 'X')]
REF = {('H', 'F0'): (-1.4883 + 1.4884, -1.5041 + 1.4884), ('H', 'F1'): (-1.4898 + 1.4884, -1.5122 + 1.4884),
       ('Mu', 'F0'): (-13.0514 + 13.0484, -13.1771 + 13.0484), ('Mu', 'F1'): (-13.0489 + 13.0484, -13.2020 + 13.0484),
       ('X', 'F0'): (0.0039, -0.4668), ('X', 'F1'): (0.0004, -0.5670)}     # r'_P, r'_N from ana1167 (minus BG of posthoc1167) and ana1168
COMP = ['E', 'B', 'X', 'L', 'S', 'p', 'c', 'o']
res = {}; okk = True
for pair, M1, G1, sub, pfx in PAIRS:
    MT = M1 + 1; mu = M1 / MT; runs = os.path.join(DD, 'out', sub, 'runs')
    ES = lambda Jr, L: mpf(mu) * 137 ** 2 * ((1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
    def PR(n, L, m1): return HA * mu ** 2 / (n ** 3 * L ** 2 * C ** 2) * m1 * ((G1 / 2 - .5) / MT + (G1 / 2) * M1 / MT) / M1
    lev = {'P': float(ES(0, 2) + mpf(mu) / 8) * HA, 'N': float(ES(1, 1) + mpf(mu) / 8) * HA}
    BGg = {g: float(-mpf(mu) ** 2 / (2 * MT) * (ES(*a) / (mpf(mu) * 137 ** 2)) ** 2 * 137 ** 2) * HA for g, a in (('P', (0, 2)), ('N', (1, 1)))}
    dES = {g: float(mdiff(lambda y: ES(a[0] - y, a[1] + y), 0)) * HA for g, a in (('P', (0, 2)), ('N', (1, 1)))}   # d level / dL at fixed J [MHz]
    P(f'== {pair}: M1 {M1} mu {mu:.12f} 1-mu {1 - mu:.6e}; BG P {BGg["P"]:+.4f} N {BGg["N"]:+.4f} MHz; dE/dL|J: P {dES["P"]:+.1f} N {dES["N"]:+.1f} MHz')
    for ch in ('F0', 'F1'):
        for g, L0 in (('P', 2.), ('N', 1.)):
            path = os.path.join(runs, pfx + g + '_' + ch + '.txt'); R = rd(path, L0, 1); c = cols(path)
            rp = av(R, 'D', *LW) - lev[g] - R['pr'] - BGg[g]; x = av(R, 'x', *LW); dx = dES[g] * x
            q = {'t': c['t']}; q.update({pf + k: c[pf + k] for k in COMP for pf in 'WNI'})
            bal = {key: av(q, key, *LW) for key in q if key != 't'}
            wsd = {key: float(np.std([av(q, key, *w) for w in W7], ddof=1)) for key in q if key != 't'}
            rw = [av(R, 'D', *w) - lev[g] - R['pr'] - BGg[g] for w in W7]
            res[pair, ch, g] = dict(rp=rp, x=x, dx=dx, bal=bal, wsd=wsd, rsd=float(np.std(rw, ddof=1)), mu=mu)
            ref = REF[pair, ch][0 if g == 'P' else 1]; okk &= abs(rp - ref) <= 1e-3 and R['ok']
            P(f'  {ch} {g}: r\' {rp:+.4f} MHz (ref {ref:+.4f}); x {x:+.3e} -> dE/dL x {dx:+.4f} MHz ({dx * MHZ:+.2e} ueV); std okien r\' {res[pair, ch, g]["rsd"]:.4f}')
            P('     N: ' + ' '.join(f'{k} {bal["N" + k]:+.3e}' for k in COMP))
            P('     W: ' + ' '.join(f'{k} {bal["W" + k]:+.3e}' for k in COMP))
            P('     I: ' + ' '.join(f'{k} {bal["I" + k]:+.3e}' for k in COMP))
P(f'H1172k: {"TAK" if okk else "NIE"} (r\' P i N odtworzone do 1e-3 MHz wobec 1167/1168)')
# H1172x: does the L offset explain the 2P1/2 residual? (mean over F)
xs = []
for pair, *_ in PAIRS:
    rN = np.mean([res[pair, ch, 'N']['rp'] for ch in ('F0', 'F1')]); dN = np.mean([res[pair, ch, 'N']['dx'] for ch in ('F0', 'F1')])
    xs.append(abs(rN - dN) <= 0.2 * abs(rN)); P(f'  {pair}: srednia F r\'_N {rN:+.4f}, dE/dL x {dN:+.4f} MHz, udzial {dN / rN:+.3f}')
P(f'H1172x: {"TAK" if all(xs) else "NIE"} (x tlumaczy reszte 2P1/2 do 20 % przy wszystkich trzech masach)')
# H1172s: mass-dependent balance components specific to the N orbit: Q = a + b (1 - mu) on the three masses (mean over F)
cand = []
for key in ['N' + k for k in COMP] + ['W' + k for k in COMP] + ['I' + k for k in COMP]:
    bb = {}
    for g in 'NP':
        y = np.array([np.mean([res[pair, ch, g]['bal'][key] for ch in ('F0', 'F1')]) for pair, *_ in PAIRS]); xx = np.array([1 - res[pair, 'F0', g]['mu'] for pair, *_ in PAIRS])
        b, a = np.polyfit(xx, y, 1); lin = float(np.max(np.abs(y - (a + b * xx)))); bb[g] = (a, b, lin, b * xx[2])
    sig = max(res['X', ch, 'N']['wsd'][key] for ch in ('F0', 'F1'))
    isc = abs(bb['N'][3]) >= 10 * sig and abs(bb['N'][3]) > 0 and abs(bb['P'][3]) <= 0.3 * abs(bb['N'][3])
    if isc: cand.append(key)
    P(f'  {key}: N a {bb["N"][0]:+.3e} b(1-mu_X) {bb["N"][3]:+.3e} (nielin. {bb["N"][2]:.1e}, std okna X {sig:.1e}); P b(1-mu_X) {bb["P"][3]:+.3e}' + ('  <- kandydat' if isc else ''))
P(f'H1172s: kandydaci {cand if cand else "brak"}')
open(os.path.join(DD, 'out', 'ana1172.txt'), 'w').write('\n'.join(OUT) + '\n')
