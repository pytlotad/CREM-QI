# Audit 1113: rules H1113h, d, g, f (prereg1113.txt).  python3 -B ana1113.py [env RUNS = runs of 1113 (H 0.00125); A11 = unpacked runs of 1111 (H 0.0025); SC = time scale for dry runs]
# Reading of 1112: J_orb = J_tot + Lcm p; D as in 1097 / 1111 (c.m. correction); line = <D(2P3/2)> (50 - 200 tys.) - <D(2P1/2)> (50 - 300 tys.), sin^4 weights; deviation from Dirac + a_e + proton.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); A11 = os.environ['A11']; SC = float(os.environ.get('SC', 1)); H = {}; pr = lambda t: print(t, flush=True)
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')].replace("H = {}; pr = lambda t: print(t, flush=True)", ''))
def rdw(d, nm, L0): r = rd(os.path.join(d, nm + '.txt'), L0, 1); r['t'] = r['t'] / (SC if d == RUNS else 1); return r
WN, WP = (5e4, 3e5), (5e4, 2e5); V = {}; X = {}; ok = True
for lab, d in (('H 0,0025 (1111)', A11), ('H 0,00125', RUNS)):
    for c in ('F0', 'F1'):
        n, u = rdw(d, 'N_' + c, 1.), rdw(d, 'P_' + c, 2.); ok &= n['ok'] and u['ok']; ln = lambda a, b: av(u, 'D', *WP) - av(n, 'D', a, b) - DIR[2] - u['pr'] + n['pr']
        v = V[lab, c] = ln(*WN); X[lab, c] = av(n, 'x', *WN); t = DIR[2] + AE(2, 2., .5) - AE(2, 1., -.5) + u['pr'] - n['pr'] + v
        pr(f"{lab} {c}: odchylka {v:+.4f} MHz = {v * 4.135667696e-3:+.1e} ueV; okna 50-175 / 175-300 tys. {ln(5e4, 175e3):+.4f} / {ln(175e3, 3e5):+.4f}; srednie x {X[lab, c]:+.2e}; poziom 2P3/2 {av(u, 'D', *WP):.4f}, 2P1/2 {av(n, 'D', *WN):.4f} MHz; {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
a, b = 'H 0,0025 (1111)', 'H 0,00125'
for c in ('F0', 'F1'): pr(f"{c}: zmiana przy polowie kroku {V[b, c] - V[a, c]:+.4f} MHz; ekstrapolacja H -> 0 (H^2) {V[b, c] + (V[b, c] - V[a, c]) / 3:+.4f}, (H^4) {V[b, c] + (V[b, c] - V[a, c]) / 15:+.4f}")
H['h'] = ok; H['d'] = all(abs(V[b, c] - V[a, c]) <= .005 for c in ('F0', 'F1')); H['g'] = abs(V[b, 'F1']) > .015; H['f'] = abs((V[b, 'F1'] - V[b, 'F0']) - (V[a, 'F1'] - V[a, 'F0'])) <= .003
for q in 'hdgf': pr(f"H1113{q}: {'TAK' if H[q] else 'NIE'}")
