# Audit 1256: linearity of D(KAPPA) for track-1116 1S (RCAN 1, C 137): points k2 (new), k4 (1244 C1), k8 (1245 C1k8), k16 (new, report).
# Reading as ana1245 (rdn), target Sommerfeld(mu) + BG; kappa = q C^2.
import os, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137; KD = -0.744132
def rdn(path, n):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, Jr=c['Jr'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
a = 1 / mpf(Cv); f = (1 + a ** 2 / (1 - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
T = float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / 2) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1256'; os.makedirs(tmp, exist_ok=True)
for sec, nm in ((1244, 'C1.txt'), (1245, 'C1k8.txt')):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) == nm], filter='data')
def find(sec, nm): return [os.path.join(x, nm) for x, _, fl in os.walk(os.path.join(tmp, str(sec))) if nm in fl][0]
F = {2: os.path.join(RUNS, 'C1k2.txt'), 4: find(1244, 'C1.txt'), 8: find(1245, 'C1k8.txt'), 16: os.path.join(RUNS, 'C1k16.txt')}
V, ok = {}, {}
for k, fn in F.items():
    R = rdn(fn, 1); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); V[k] = av(R, 'D', *WL)
    jl = float(R['J'][u].mean() - 1); jr = float(R['Jr'][u].mean() - .5); ok[k] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  1S k{k}: END bez STOP {R["ok"]}, J - 1 {jl:+.3e}, J_r - 1/2 {jr:+.3e}; D {V[k]:+.4f} MHz, D - T {V[k] - T:+.4f}, kappa {(V[k] - T) / T * Cv ** 2:+.4f}')
P(f"V (C1k2 poprawny): {'TAK' if ok[2] else 'NIE'};  C1k16 (raport): {'poprawny' if ok[16] else 'NIE'}")
dev = V[2] - (3 * V[4] - V[8]) / 2; D0l = 2 * V[4] - V[8]; D0q = 8 / 3 * V[2] - 2 * V[4] + V[8] / 3
kl, kq = (D0l - T) / T * Cv ** 2, (D0q - T) / T * Cv ** 2
P(f'dev = D(k2) - prosta(k4, k8) {dev:+.4f} MHz;  kappa0 liniowe {kl:+.4f} (reszta {kl - KD:+.4f}), kwadratowe {kq:+.4f} (reszta {kq - KD:+.4f}); D0q - D0l {D0q - D0l:+.4f} MHz')
lin16 = 2 * V[8] - V[4]; par16 = V[2] * (16 - 4) * (16 - 8) / ((2 - 4) * (2 - 8)) + V[4] * (16 - 2) * (16 - 8) / ((4 - 2) * (4 - 8)) + V[8] * (16 - 2) * (16 - 4) / ((8 - 2) * (8 - 4))
P(f'raport k16: D {V[16]:+.4f}, prosta(k4, k8) {lin16:+.4f} ({V[16] - lin16:+.4f}), parabola(k2, k4, k8) {par16:+.4f} ({V[16] - par16:+.4f}) MHz')
v = 'liniowe' if abs(dev) <= .15 else ('krzywizna' if dev <= -.41 else 'posrednie')
P(f'H1256 (GLOWNA): {v}')
if v == 'krzywizna': P(f"H1256s: reszta_q {kq - KD:+.4f} -> {'TAK' if abs(kq - KD) <= .2 else 'NIE'}")
P('kanaly: bez spinu -- p-Ps = o-Ps (F = 0 = F = 1) z konstrukcji')
open(os.path.join(DD, 'out', 'ana1256.txt'), 'w').write('\n'.join(OUT) + '\n')
