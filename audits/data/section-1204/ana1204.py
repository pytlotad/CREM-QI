# Audit 1204: rules H1204h, k, c, p (prereg1204.txt).  Spinless track-1116 lines of 1169 on the Langer S orbit (n 2, L 1/2) for H, X (M1 50), Ps.
# Level reading as ana1169 (reading 1112, D in MHz); target T = HA (mu c^2 (f(Jr, L) - 1) + mu / 8) + BG, BG = -mu^2 (f - 1)^2 c^2 / (2 M) HA, Q = D / T.
# CHECK=1169 RUNS=<unpacked 1169 runs>: reproduces ana1169 (circular n 2, L 2, window 3e5 - 1e6) with the same code path.
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []; CHK = os.environ.get('CHECK') == '1169'
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD
pr = lambda t: print(t, flush=True); RUNS = RUNS0
def P(t): OUT.append(t); pr(t)
MHZ = 4.135667696e-3; fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5)
JR, L0 = (0, 2) if CHK else (mpf(3) / 2, mpf(1) / 2); WE, WL = ((3e5, 1e6),) * 2 if CHK else ((5e3, 2e4), (1e5, 2e5)); WH = ((1e5, 1.5e5), (1.5e5, 2e5))
names = (('ZH', ''), ('ZX', ''), ('ZP', '')) if CHK else tuple((z, k) for z in ('ZH', 'ZX', 'ZP') for k in ('_k2', '_k4'))
Q = {}; ok = {}
for name, kk in names:
    M1 = {'ZH': 1836.15267343, 'ZX': 50.0, 'ZP': 1.0}[name]; MT = M1 + 1; mu = M1 / MT; f = fr(JR, L0)
    lev = float(mu * 137 ** 2 * (f - 1) + mpf(mu) / 8) * HA; BG = float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * 137 ** 2) * HA; T = lev + BG
    fn = os.path.join(RUNS, name + kk + '.txt'); c = cols(fn); R = rd(fn, float(L0), 1); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi)
    jw = lambda a, b: float(J[(c['t'] >= a) & (c['t'] <= b)].mean() - 2)
    dE, dL = av(R, 'D', *WE), av(R, 'D', *WL); h1, h2 = (av(R, 'D', *w) for w in WH) if not CHK else (dL, dL); x = av(R, 'x', *WL); jl = jw(*WL)
    Q[name + kk] = dL / T; ok[name + kk] = R['ok'] and abs(jl) <= 1e-4 and abs(x) <= 1e-3
    P(f"{name + kk}: M1 {M1} mu {mu:.12f} nu {mu / MT:.6e}; cel T = Sommerfeld(mu) {lev:+.4f} + BG {BG:+.4f} = {T:+.4f} MHz ({T * MHZ:+.4e} ueV)")
    P(f"  END bez STOP {R['ok']}; J - 2: start {jw(*WE):+.3e}, pozno {jl:+.3e}; x pozno {x:+.3e}")
    P(f"  poziom D: okno wczesne {WE[0]:.0f}-{WE[1]:.0f} {dE:+.4f} MHz (Q {dE / T:.5f}), pozne {WL[0]:.0f}-{WL[1]:.0f} {dL:+.4f} MHz (Q {dL / T:.5f}); polowki {h1:+.4f} / {h2:+.4f} MHz")
    P(f"  D - T = {dL - T:+.4f} MHz = {299792.458 / abs(dL - T) if dL != T else float('inf'):.3f} mm = {(dL - T) * MHZ:+.4e} ueV; D - Sommerfeld(mu) bez BG {dL - lev:+.4f} MHz")
if not CHK:
    P(f"H1204h: {'TAK' if all(ok.values()) else 'NIE'} (" + ', '.join(f"{k} {'TAK' if v else 'NIE'}" for k, v in ok.items()) + ')')
    kq = {z: Q[z + '_k4'] - Q[z + '_k2'] for z in ('ZH', 'ZX', 'ZP')}
    P(f"H1204k: {'TAK' if all(abs(v) <= .01 for v in kq.values()) else 'NIE'} (Q(k4) - Q(k2): " + ', '.join(f'{k} {v:+.5f}' for k, v in kq.items()) + '; prog 0,01)')
    P(f"H1204c: {'TAK' if abs(Q['ZH_k2'] - 1) <= .01 else 'NIE'} (wodor Q {Q['ZH_k2']:.5f}, prog |Q - 1| <= 0,01)")
    q = Q['ZP_k2']; cls = 'A (|Q - 1| <= 0,02: niedobor 923 nalezy do linii 923)' if abs(q - 1) <= .02 else ('B (0,85-0,89: niedobor ogolny)' if .85 <= q <= .89 else 'C (ani A, ani B)')
    P(f"H1204p: {'TAK' if cls[0] == 'A' else 'NIE'} (Ps Q {q:.5f}, klasa {cls}); ZX Q {Q['ZX_k2']:.5f}")
    P('kanaly: bez spinu p-Ps = o-Ps i wodor F = 0 = F = 1 z konstrukcji (ten sam bieg)')
    open(os.path.join(DD, 'out', 'ana1204.txt'), 'w').write('\n'.join(OUT) + '\n')
