# Audit 1102 post hoc (after the verdicts): continuation GAM 1e-5 -> 1e-6 -> 1 / (2 tau) with the start at the previous L, form P; window of U0.   F=<force1102> python3 -B posthoc1102.py
import os
D = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D, '..', 'ana1102.py'); s = open(P).read(); __file__ = P; exec(s[:s.index('if DRY:')])
def lk(U, g, W, L0):
    src = s[s.index('def lock(a):'):s.index('def mp_(')].replace('1 + 3.1e-8 - (.04 * g if form == 0 else 0)', repr(L0)); ns = dict(globals()); exec(src, ns); return ns['lock']((1, U, U, g, W))
t0 = TAU / 10
def ch(a):
    U, W = a; L = 1.; o = []
    for g in (1e-5, 1e-6, 1e-7, GA): r = lk(U, g, W, L); o.append((g, r)); L = 1 + r['L']
    return o
js = [(1e-8, 2.), (1e-7, 2.), (3e-7, 2.), (1e-6, 2.), (1e-7, .5), (1e-7, .25)]
with ThreadPoolExecutor(4) as ex: R = list(ex.map(ch, js))
for (U, W), o in zip(js, R):
    for g, r in o[-2:]: pr(f"P U0 {U:.0e} W {W} GAM {g:.2e}: {'blokada' if r['ok'] else 'BRAK'} L - 1 {r['L']:+.4e} krok {r['r']:+.0e} | mech {r['dev']:+.3e} V {r['V']:+.3e} MHz | 1 - <cos> psi {1 - r['c'][0]:.2e} chi {1 - r['c'][1]:.2e}")
for n, g in ((1, 0.), (2, GA)): pr(f'mapa n {n}, czas tau / 10: ' + '; '.join(f'U0 {U:.0e} {mp_(n, g, U, t0)[0]:.3f}' for U in (5e-8, 1e-7, 2e-7, 4e-7, 8e-7)))
