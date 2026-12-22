# Audit 1244: causal test of 1243 -- track 1116 with the canonical chi clock (RCAN 1) vs the same references with the kinetic chi clock
# (1S: S1_ZP_k4 of 1207, 2S: ZP_k4 of 1204; C 137, KAPPA 4e-6).  Reading as ana1207 (rdn), target Sommerfeld(mu) + BG; kappa = q C^2.
import os, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137
def rdn(path, n, L0):   # as ana1207
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, Jr=c['Jr'], x=c['L'] - c['Lcm'] - L0, D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
def tgt(n):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (n - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1244'; os.makedirs(tmp, exist_ok=True)
for sec, nm in ((1207, 'S1_ZP_k4.txt'), (1204, 'ZP_k4.txt')):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) == nm], filter='data')
def find(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
F = {('1S', 'kin'): find(1207, 'S1_ZP_k4.txt'), ('2S', 'kin'): find(1204, 'ZP_k4.txt'), ('1S', 'can'): os.path.join(RUNS, 'C1.txt'), ('2S', 'can'): os.path.join(RUNS, 'C2.txt')}
KD = {'1S': -0.744132, '2S': -0.685797}; KL = {'1S': 0.779998, '2S': 1.12595}; XP = {'1S': -6.66e-6, '2S': -1.665e-6}   # 1241, 1243 (C 137)
K, ok = {}, {}
for (o, ck), fn in F.items():
    n = int(o[0]); R = rdn(fn, n, .5); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); T = tgt(n); Dv = av(R, 'D', *WL); q = (Dv - T) / T; K[o, ck] = q * Cv ** 2
    jl = float(R['J'][u].mean() - n); jr = float(R['Jr'][u].mean() - (n - .5)); x = av(R, 'x', *WL)
    ok[o, ck] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  {o} chi {ck}: END bez STOP {R["ok"]}, J - n {jl:+.3e}, J_r(kolumna) - (n - 1/2) {jr:+.3e}, x = <L_kin> - 1/2 {x:+.4e}; D {Dv:+.4f} MHz, D - T {Dv - T:+.4f}, q {q:+.5e}, kappa {K[o, ck]:+.4f}')
    if ck == 'can': P(f'     V2 (raport): x wobec przewidywania z 1243 {XP[o]:+.3e}: stosunek {x / XP[o]:.3f}')
P(f"V1 (biegi RCAN poprawne, blokady J i J_r): {'TAK' if ok['1S', 'can'] and ok['2S', 'can'] else 'NIE'}")
for o in ('1S', '2S'):
    dm = K[o, 'can'] - K[o, 'kin']; dp = KD[o] - KL[o]; e = dm / dp - 1
    v = 'przyczyna potwierdzona' if abs(e) <= .10 else ('nie potwierdzona' if abs(e) > .25 else 'posrednie')
    P(f'H1244 {o}: Delta kappa (kan - mech) {dm:+.4f}, przewidywanie (Darwin kan - Darwin lab) {dp:+.4f}, odchylka wzgledna {e:+.3f} -> {v}')
    P(f'   raport: kappa kan {K[o, "can"]:+.4f} wobec Darwina kanonicznego {KD[o]:+.4f} (reszta {K[o, "can"] - KD[o]:+.4f}; przy chi mech. reszta {K[o, "kin"] - KL[o]:+.4f})')
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1244.txt'), 'w').write('\n'.join(OUT) + '\n')
