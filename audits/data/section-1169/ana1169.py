# Audit 1169: rules H1169a, h, s, r (prereg1169.txt).  Spinless circular torus n 2, L 2 (track 1116 line, MS 0) for H, X (M1 50), Ps (M1 1).
# Level residual as ana1167/1168 (reading 1112): r = D - HA (ES(0, 2) + mu/8) [pr = 0 without spin]; r' = r - BG, BG = -mu^2 (f - 1)^2 c^2 / (2 M).
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
pr = lambda t: print(t, flush=True); RUNS = RUNS0
def P(t): OUT.append(t); pr(t)
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6); MHZ = 4.135667696e-3; ok = {}
fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5)
for name, M1, tol, stol in (('ZH', 1836.15267343, .005, .03), ('ZX', 50.0, .005, .03), ('ZP', 1.0, .1, .1)):
    MT = M1 + 1; mu = M1 / MT
    lev = float(mu * 137 ** 2 * (fr(0, 2) - 1) + mpf(mu) / 8) * HA; BG = float(-mpf(mu) ** 2 / (2 * MT) * (fr(0, 2) - 1) ** 2 * 137 ** 2) * HA
    c = cols(os.path.join(RUNS, name + '.txt')); R = rd(os.path.join(RUNS, name + '.txt'), 2., 1)
    Jo = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = c['t'] <= 15000; ja = float(Jo[u].mean() - 2)
    x = av(R, 'x', *LW); r = av(R, 'D', *LW) - lev; rp = r - BG; wr = [av(R, 'D', *w) - lev - BG for w in W7]; sd = float(np.std(wr, ddof=1))
    ok[name] = dict(a=abs(ja) <= 1e-5, h=R['ok'] and abs(x) <= 1e-4, s=sd <= stol, r=abs(rp) <= tol and (name != 'ZP' or abs(r) > 1.0))
    P(f"{name}: M1 {M1} mu {mu:.12f} nu {mu / MT:.6e}; model HA(ES + mu/8) {lev:+.4f} MHz; BG {BG:+.4f} MHz ({BG * MHZ:+.3e} ueV)")
    P(f"  start: srednie J-2 (t <= 15000) {ja:+.3e}; ok {R['ok']} x {x:+.2e}; okna r' " + ' '.join(f'{v:+.4f}' for v in wr) + f"; std {sd:.4f}")
    P(f"  r (bez odrzutu) {r:+.4f} MHz ({r * MHZ:+.3e} ueV); r' = r - BG {rp:+.4f} MHz ({rp * MHZ:+.3e} ueV); prog {tol}")
for q in 'ahsr':
    P(f"H1169{q}: {'TAK' if all(v[q] for v in ok.values()) else 'NIE'} (" + ', '.join(f"{k} {'TAK' if v[q] else 'NIE'}" for k, v in ok.items()) + ')')
if RUNS0 == os.path.join(DD, 'out', 'runs'): open(os.path.join(DD, 'out', 'ana1169.txt'), 'w').write('\n'.join(OUT) + '\n')
