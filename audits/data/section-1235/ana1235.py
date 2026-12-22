# Audit 1235: spinless Ps n = 2 of track 1116 at C = 274 vs C = 137 (references 1204 ZP_k2, 1205 P_ZP_k2).  Reading and target as ana1205
# (code of ana1112 executed to its shift-run part); target at C 274 with alpha = 1/274, C^2 = 274^2.  q = (D - T) / T per orbit;
# A = S - P; D2 - D1 with the 1S values of 1233 (C 137 -6.9882, C 274 -0.4141 MHz).  r = q(274) / q(137).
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
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1235'; os.makedirs(tmp, exist_ok=True)
for sec, nm in ((1204, 'ZP_k2.txt'), (1205, 'P_ZP_k2.txt')):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) == nm], filter='data')
def find(root, nm): return [os.path.join(a, nm) for a, _, f in os.walk(root) if nm in f][0]
F = {('S', 137): find(os.path.join(tmp, '1204'), 'ZP_k2.txt'), ('P', 137): find(os.path.join(tmp, '1205'), 'P_ZP_k2.txt'),
     ('S', 274): os.path.join(RUNS, 'S274.txt'), ('P', 274): os.path.join(RUNS, 'P274.txt')}
OR = {'S': (mpf(3) / 2, mpf(1) / 2, .5), 'P': (mpf(1) / 2, mpf(3) / 2, 1.5)}
V, T, ok = {}, {}, {}
for (o, Cv), fn in F.items():
    Jr, L, L0 = OR[o]; c = cols(fn); R = rd(fn, L0, 1); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = (c['t'] >= WL[0]) & (c['t'] <= WL[1])
    jl = float(J[u].mean() - 2); x = av(R, 'x', *WL); V[o, Cv] = av(R, 'D', *WL); T[o, Cv] = tgt(Jr, L, Cv); ok[o, Cv] = R['ok'] and abs(jl) <= 1e-4 and abs(x) <= 1e-3
    P(f'  {o} C {Cv}: END bez STOP {R["ok"]}, J - 2 {jl:+.3e}, x {x:+.3e}; D {V[o, Cv]:+.4f} MHz, cel {T[o, Cv]:+.4f}, D - T {V[o, Cv] - T[o, Cv]:+.4f} MHz, q {(V[o, Cv] - T[o, Cv]) / T[o, Cv]:+.4e}')
P(f"H1235h (biegi C 274 poprawne): {'TAK' if ok['S', 274] and ok['P', 274] else 'NIE'}")
def cls(r): return 'relatywistyczna' if .2 <= r <= .3 else ('stala' if .85 <= r <= 1.15 else 'inna')
q = lambda d, t: d / t
rr = {}
for o in 'SP': rr[o] = q(V[o, 274] - T[o, 274], T[o, 274]) / q(V[o, 137] - T[o, 137], T[o, 137]); P(f'  r_{o} = {rr[o]:.4f} ({cls(rr[o])})')
dA = {Cv: (V['S', Cv] - V['P', Cv]) - (T['S', Cv] - T['P', Cv]) for Cv in (137, 274)}; tA = {Cv: T['S', Cv] - T['P', Cv] for Cv in (137, 274)}
rr['A'] = q(dA[274], tA[274]) / q(dA[137], tA[137])
P(f"  A: C 137 {V['S', 137] - V['P', 137]:+.4f} (cel {tA[137]:+.4f}, odchylka {dA[137]:+.4f}); C 274 {V['S', 274] - V['P', 274]:+.4f} (cel {tA[274]:+.4f}, odchylka {dA[274]:+.4f}); r_A = {rr['A']:.4f}")
D1 = {137: -6.9882, 274: -0.4141}; T1 = {137: -114980.4613, 274: -28742.6812}
dD = {Cv: (V['S', Cv] - T['S', Cv]) - D1[Cv] for Cv in (137, 274)}; tD = {Cv: T['S', Cv] - T1[Cv] for Cv in (137, 274)}
rr['D'] = q(dD[274], tD[274]) / q(dD[137], tD[137])
P(f"  D2 - D1: odchylka C 137 {dD[137]:+.4f} (cel {tD[137]:+.4f}), C 274 {dD[274]:+.4f} (cel {tD[274]:+.4f}); r_D = {rr['D']:.4f}")
P(f"H1235c (GLOWNA, A i D2 - D1): A {cls(rr['A'])}, D2 - D1 {cls(rr['D'])}; raport S {cls(rr['S'])}, P {cls(rr['P'])}")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1235.txt'), 'w').write('\n'.join(OUT) + '\n')
