# Audit 1236: KAPPA -> 0 extrapolation of the spinless Ps n = 2 levels of track 1116 at C = 137 (1204/1205 k2, k4) and C = 274
# (1235 k2 from archive, 1236 k4): D0 = 2 D(k2) - D(k4) (KAPPA 2e-6, 4e-6; linear).  Reading and target as ana1235.  r0 = q0(274) / q0(137).
import os, re, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5)
def tgt(Jr, L, Cv):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (Jr + ms(mpf(L) ** 2 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / 8) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1236'; os.makedirs(tmp, exist_ok=True)
for sec, nms in ((1204, ('ZP_k2.txt', 'ZP_k4.txt')), (1205, ('P_ZP_k2.txt', 'P_ZP_k4.txt')), (1235, ('S274.txt', 'P274.txt'))):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) in nms], filter='data')
def find(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
F = {('S', 137, 2): find(1204, 'ZP_k2.txt'), ('S', 137, 4): find(1204, 'ZP_k4.txt'), ('P', 137, 2): find(1205, 'P_ZP_k2.txt'), ('P', 137, 4): find(1205, 'P_ZP_k4.txt'),
     ('S', 274, 2): find(1235, 'S274.txt'), ('P', 274, 2): find(1235, 'P274.txt'), ('S', 274, 4): os.path.join(RUNS, 'S274k4.txt'), ('P', 274, 4): os.path.join(RUNS, 'P274k4.txt')}
OR = {'S': (mpf(3) / 2, mpf(1) / 2, .5), 'P': (mpf(1) / 2, mpf(3) / 2, 1.5)}
V, T, ok = {}, {}, {}
for (o, Cv, k), fn in F.items():
    Jr, L, L0 = OR[o]; c = cols(fn); R = rd(fn, L0, 1); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = (c['t'] >= WL[0]) & (c['t'] <= WL[1])
    jl = float(J[u].mean() - 2); x = av(R, 'x', *WL); V[o, Cv, k] = av(R, 'D', *WL); T[o, Cv] = tgt(Jr, L, Cv); ok[o, Cv, k] = R['ok'] and abs(jl) <= 1e-4 and abs(x) <= 1e-3
    P(f'  {o} C {Cv} k{k}: END bez STOP {R["ok"]}, J - 2 {jl:+.3e}, x {x:+.3e}; D {V[o, Cv, k]:+.4f} MHz, D - T {V[o, Cv, k] - T[o, Cv]:+.4f}')
P(f"H1236h (biegi k4 przy C 274 poprawne): {'TAK' if ok['S', 274, 4] and ok['P', 274, 4] else 'NIE'}")
def cls(r): return 'relatywistyczna' if .2 <= r <= .3 else ('stala' if .85 <= r <= 1.15 else 'inna')
V0 = {(o, Cv): 2 * V[o, Cv, 2] - V[o, Cv, 4] for o in 'SP' for Cv in (137, 274)}
q0 = {}; rr = {}
for o in 'SP':
    for Cv in (137, 274): q0[o, Cv] = (V0[o, Cv] - T[o, Cv]) / T[o, Cv]; P(f'  {o} C {Cv}: D0 {V0[o, Cv]:+.4f}, D0 - T {V0[o, Cv] - T[o, Cv]:+.4f} MHz, q0 {q0[o, Cv]:+.4e}; nachylenie k4 - k2 {V[o, Cv, 4] - V[o, Cv, 2]:+.4f} MHz')
    rr[o] = q0[o, 274] / q0[o, 137]; P(f'  r0_{o} = {rr[o]:.4f} ({cls(rr[o])})')
dA = {Cv: (V0['S', Cv] - V0['P', Cv]) - (T['S', Cv] - T['P', Cv]) for Cv in (137, 274)}; tA = {Cv: T['S', Cv] - T['P', Cv] for Cv in (137, 274)}
rr['A'] = (dA[274] / tA[274]) / (dA[137] / tA[137])
P(f"  A0: odchylka C 137 {dA[137]:+.4f} MHz, C 274 {dA[274]:+.4f}; r0_A = {rr['A']:.4f} ({cls(rr['A'])})")
sl = {Cv: (V['S', Cv, 4] - V['S', Cv, 2]) / T['S', Cv] for Cv in (137, 274)}
P(f"  raport: nachylenie KAPPA S wzglednie C 274 / C 137 = {sl[274] / sl[137]:.4f} (stala blokady: ~1)")
P(f"H1236c (GLOWNA, r0_S i r0_A): S {cls(rr['S'])}, A {cls(rr['A'])}; raport P {cls(rr['P'])}")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1236.txt'), 'w').write('\n'.join(OUT) + '\n')
