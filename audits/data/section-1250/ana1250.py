# Audit 1250: is the classical alpha^6 remainder of the 1S torus (RCAN 1: kappa0 -0.356 vs Darwin -0.744, R +0.388; 1245/1246) the
# self-reaction pair LL + orbit-averaged return SAVG?  kappa at k4 without the pair (N1, N2) vs with it (C1, C2 of 1244).  Reading as ana1244 (rdn).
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
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1250'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(DD, '..', 'section-1244', 'runs', 'runs1244.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('C1.txt', 'C2.txt')], filter='data')
def find(nm): return [os.path.join(a_, nm) for a_, _, f_ in os.walk(tmp) if nm in f_][0]
F = {('1S', 'z LL'): find('C1.txt'), ('2S', 'z LL'): find('C2.txt'), ('1S', 'bez LL'): os.path.join(RUNS, 'N1.txt'), ('2S', 'bez LL'): os.path.join(RUNS, 'N2.txt')}
K, ok = {}, {}
for (o, v), fn in F.items():
    n = int(o[0]); R = rdn(fn, n, .5); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); T = tgt(n); Dv = av(R, 'D', *WL); K[o, v] = (Dv - T) / T * Cv ** 2
    jl = float(R['J'][u].mean() - n); jr = float(R['Jr'][u].mean() - (n - .5)); x = av(R, 'x', *WL); ok[o, v] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  {o} {v}: END bez STOP {R["ok"]}, J - n {jl:+.3e}, J_r - (n - 1/2) {jr:+.3e}, x {x:+.4e}; D {Dv:+.4f} MHz, D - T {Dv - T:+.4f}, kappa {K[o, v]:+.4f}')
P(f"V1 (biegi bez pary LL poprawne): {'TAK' if ok['1S', 'bez LL'] and ok['2S', 'bez LL'] else 'NIE'}")
R0 = 0.3880
for o in ('1S', '2S'):
    d = K[o, 'bez LL'] - K[o, 'z LL']; T = tgt(int(o[0])); P(f'  {o}: Delta kappa (bez LL - z LL) {d:+.4f} (Delta D {d * T / Cv ** 2:+.4f} MHz)')
    if o == '1S':
        f = -d / R0; v = 'reszta z pary LL / SAVG' if .75 <= f <= 1.25 else ('nie z pary LL' if abs(d) <= .08 else 'czesciowo / inna')
        P(f'H1250 (GLOWNA, 1S): -Delta / R(1S) = {f:+.3f} (R +0,3880) -> {v}')
    else: P(f"  raport 2S: |Delta| {abs(d):.4f} ({'<= 0,08 -- para bez wplywu' if abs(d) <= .08 else '> 0,08'})")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1250.txt'), 'w').write('\n'.join(OUT) + '\n')
