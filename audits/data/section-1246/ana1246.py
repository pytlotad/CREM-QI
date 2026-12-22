# Audit 1246: C scaling of the 1S remainder of track 1116 with the canonical chi clock (RCAN 1): kappa0 (KAPPA -> 0, D0 = 2 D(k4) - D(k8))
# at C 137 (1244 C1, 1245 C1k8) and C 274 (this audit) vs the exact canonical Darwin (1241).  Reading as ana1207 (rdn), target Sommerfeld(mu) + BG.
import os, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5)
def rdn(path, n, L0):   # as ana1207
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, Jr=c['Jr'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
def tgt(n, Cv):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (n - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1246'; os.makedirs(tmp, exist_ok=True)
for sec, nms in ((1244, ('C1.txt',)), (1245, ('C1k8.txt',)), (1230, ('Z274.txt',))):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) in nms], filter='data')
def find(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
F = {(137, 4): find(1244, 'C1.txt'), (137, 8): find(1245, 'C1k8.txt'), (274, 4): os.path.join(RUNS, 'K4C274.txt'), (274, 8): os.path.join(RUNS, 'K8C274.txt')}
KD = {137: -0.744132, 274: -0.744069}; KL274 = 0.779821   # 1241; 1243 (kappa_lab C 274)
V, ok = {}, {}
for (Cv, k), fn in F.items():
    R = rdn(fn, 1, .5); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); T = tgt(1, Cv); V[Cv, k] = av(R, 'D', *WL)
    jl = float(R['J'][u].mean() - 1); jr = float(R['Jr'][u].mean() - .5); ok[Cv, k] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  1S C {Cv} k{k} chi kan.: END bez STOP {R["ok"]}, J - 1 {jl:+.3e}, J_r - 1/2 {jr:+.3e}; D {V[Cv, k]:+.4f} MHz, D - T {V[Cv, k] - T:+.4f}, kappa {(V[Cv, k] - T) / T * Cv ** 2:+.4f}')
P(f"V1 (nowe biegi poprawne): {'TAK' if ok[274, 4] and ok[274, 8] else 'NIE'}")
R = rdn(find(1230, 'Z274.txt'), 1, .5); T = tgt(1, 274); kk = (av(R, 'D', *WL) - T) / T * 274 ** 2; kc = (V[274, 4] - T) / T * 274 ** 2
d = kc - kk; dp = KD[274] - KL274; P(f"V2 (zegar przy C 274, k4): kappa mech. (Z274, 1230) {kk:+.4f}, kan. {kc:+.4f}; Delta {d:+.4f} wobec {dp:+.4f} -> {'TAK' if abs(d / dp - 1) <= .01 else 'NIE'}")
Rm = {}
for Cv in (137, 274):
    T = tgt(1, Cv); K0 = ((2 * V[Cv, 4] - V[Cv, 8]) - T) / T * Cv ** 2; Rm[Cv] = K0 - KD[Cv]
    P(f'  C {Cv}: kappa0 kan. {K0:+.4f} (D0 - T {2 * V[Cv, 4] - V[Cv, 8] - T:+.4f} MHz), Darwin kan. {KD[Cv]:+.4f}, reszta R {Rm[Cv]:+.4f}; nachylenie KAPPA {V[Cv, 8] - V[Cv, 4]:+.4f} MHz')
r = Rm[274] / Rm[137]
cls = 'alpha^6 (stala w kappa)' if .85 <= r <= 1.15 else ('alpha^8' if .2 <= r <= .3 else ('stala wzgledna (numeryka)' if 3.4 <= r <= 4.6 else 'inna'))
P(f'H1246 (GLOWNA): r = R(274) / R(137) = {r:.4f} -> {cls}')
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1246.txt'), 'w').write('\n'.join(OUT) + '\n')
