# Audit 1248: 2P (orbit (2, 3/2)) of track 1116 with the canonical chi clock (RCAN 1) vs the kinetic clock (1205 P_ZP_k2, P_ZP_k4), C 137:
# Delta kappa at each KAPPA vs exact Darwin (dar1248: kappa_D,kan - kappa_lab); kappa0 (D0 = 2 D(k2) - D(k4)) vs kappa_D,kan.  Reading as ana1207 (rdn).
import os, math, json, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137; n = 2
def rdn(path, n, L0):   # as ana1207
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, Jr=c['Jr'], x=c['L'] - c['Lcm'] - L0, D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
a = 1 / mpf(Cv); f = (1 + a ** 2 / (mpf(1) / 2 + ms(mpf(9) / 4 - a ** 2)) ** 2) ** mpf(-.5)
T = float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / 8) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
Q = json.load(open(os.path.join(DD, 'out', 'dar1248.json')))
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1248'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(DD, '..', 'section-1205', 'runs', 'runs1205.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('P_ZP_k2.txt', 'P_ZP_k4.txt')], filter='data')
def find(nm): return [os.path.join(a_, nm) for a_, _, f_ in os.walk(tmp) if nm in f_][0]
F = {('kin', 2): find('P_ZP_k2.txt'), ('kin', 4): find('P_ZP_k4.txt'), ('can', 2): os.path.join(RUNS, 'PCk2.txt'), ('can', 4): os.path.join(RUNS, 'PCk4.txt')}
V, K, ok = {}, {}, {}
for (ck, k), fn in F.items():
    R = rdn(fn, n, 1.5); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); V[ck, k] = av(R, 'D', *WL); K[ck, k] = (V[ck, k] - T) / T * Cv ** 2
    jl = float(R['J'][u].mean() - n); jr = float(R['Jr'][u].mean() - .5); x = av(R, 'x', *WL); ok[ck, k] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  2P chi {ck} k{k}: END bez STOP {R["ok"]}, J - 2 {jl:+.3e}, J_r - 1/2 {jr:+.3e}, x = <L_kin> - 3/2 {x:+.4e}; D {V[ck, k]:+.4f} MHz, D - T {V[ck, k] - T:+.4f}, kappa {K[ck, k]:+.4f}')
P(f"V1 (nowe biegi RCAN poprawne): {'TAK' if ok['can', 2] and ok['can', 4] else 'NIE'}")
dp = Q['dpred']; e = {}
for k in (2, 4):
    d = K['can', k] - K['kin', k]; e[k] = d / dp - 1; P(f'  k{k}: Delta kappa {d:+.4f} (Delta D {V["can", k] - V["kin", k]:+.4f} MHz) wobec przewidywania {dp:+.4f}: odchylka wzgledna {e[k]:+.3f}')
if abs(dp) < .05: v = 'nierozstrzygalne (|przewidywanie| < 0,05)'
else: v = 'przyczyna potwierdzona' if max(abs(e[2]), abs(e[4])) <= .10 else ('nie potwierdzona' if max(abs(e[2]), abs(e[4])) > .25 else 'posrednie')
P(f'H1248d (GLOWNA): {v}')
K0 = {ck: ((2 * V[ck, 2] - V[ck, 4]) - T) / T * Cv ** 2 for ck in ('kin', 'can')}; r = K0['can'] - Q['kD137']
P(f"  kappa0: chi mech. {K0['kin']:+.4f}, chi kan. {K0['can']:+.4f} (D0 - T {2 * V['can', 2] - V['can', 4] - T:+.4f} MHz); Darwin kan. {Q['kD137']:+.4f}, kappa_lab {Q['kL137']:+.4f}")
P(f"H1248a: kappa0 kan. - kappa_D,kan = {r:+.4f} -> {'Darwin kanoniczny' if abs(r) <= .10 else ('poza' if abs(r) > .25 else 'posrednie')}")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1248.txt'), 'w').write('\n'.join(OUT) + '\n')
