# Audit 1245: KAPPA -> 0 extrapolation of track 1116 with the canonical chi clock (RCAN 1) at C 137 vs the kinetic clock:
# 1S D0 = 2 D(k4) - D(k8) (as 1207), 2S D0 = 2 D(k2) - D(k4) (as 1236).  Reading as ana1207 (rdn), target Sommerfeld(mu) + BG; kappa = q C^2.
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
    return dict(t=c['t'], J=J, Jr=c['Jr'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
def tgt(n):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (n - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1245'; os.makedirs(tmp, exist_ok=True)
for sec, nms in ((1207, ('S1_ZP_k4.txt', 'S1_ZP_k8.txt')), (1204, ('ZP_k2.txt', 'ZP_k4.txt')), (1244, ('C1.txt', 'C2.txt'))):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) in nms], filter='data')
def find(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
F = {('1S', 'kin', 'a'): find(1207, 'S1_ZP_k4.txt'), ('1S', 'kin', 'b'): find(1207, 'S1_ZP_k8.txt'), ('2S', 'kin', 'a'): find(1204, 'ZP_k2.txt'), ('2S', 'kin', 'b'): find(1204, 'ZP_k4.txt'),
     ('1S', 'can', 'a'): find(1244, 'C1.txt'), ('1S', 'can', 'b'): os.path.join(RUNS, 'C1k8.txt'), ('2S', 'can', 'a'): os.path.join(RUNS, 'C2k2.txt'), ('2S', 'can', 'b'): find(1244, 'C2.txt')}
KN = {'1S': ('k4', 'k8'), '2S': ('k2', 'k4')}; KD = {'1S': -0.744132, '2S': -0.685797}; DP = {'1S': -1.5241, '2S': -1.8117}   # 1241; 1244 prereg
V, ok = {}, {}
for (o, ck, ab), fn in F.items():
    n = int(o[0]); R = rdn(fn, n, .5); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); V[o, ck, ab] = av(R, 'D', *WL)
    jl = float(R['J'][u].mean() - n); jr = float(R['Jr'][u].mean() - (n - .5)); ok[o, ck, ab] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  {o} chi {ck} {KN[o][ab == "b"]}: END bez STOP {R["ok"]}, J - n {jl:+.3e}, J_r - (n - 1/2) {jr:+.3e}; D {V[o, ck, ab]:+.4f} MHz, kappa {(V[o, ck, ab] - tgt(n)) / tgt(n) * Cv ** 2:+.4f}')
P(f"V1 (nowe biegi RCAN poprawne): {'TAK' if ok['1S', 'can', 'b'] and ok['2S', 'can', 'a'] else 'NIE'}")
for o in ('1S', '2S'):
    T = tgt(int(o[0])); K0 = {ck: ((2 * V[o, ck, 'a'] - V[o, ck, 'b']) - T) / T * Cv ** 2 for ck in ('kin', 'can')}
    P(f'  {o}: kappa0 chi mech. {K0["kin"]:+.4f}, chi kan. {K0["can"]:+.4f} (D0 - T {2 * V[o, "can", "a"] - V[o, "can", "b"] - T:+.4f} MHz); nachylenie KAPPA mech. {V[o, "kin", "b"] - V[o, "kin", "a"]:+.4f}, kan. {V[o, "can", "b"] - V[o, "can", "a"]:+.4f} MHz')
    e = K0['can'] - KD[o]; v = 'Darwin kanoniczny' if abs(e) <= .10 else ('poza' if abs(e) > .25 else 'posrednie')
    P(f'H1245a {o} (GLOWNA): kappa0 kan. {K0["can"]:+.4f} wobec Darwina kanonicznego {KD[o]:+.4f}, reszta {e:+.4f} -> {v}')
    d = K0['can'] - K0['kin']; P(f"H1245b {o}: Delta kappa0 {d:+.4f} wobec {DP[o]:+.4f}, roznica {d - DP[o]:+.4f} -> {'TAK' if abs(d - DP[o]) <= .05 else 'NIE'}")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1245.txt'), 'w').write('\n'.join(OUT) + '\n')
