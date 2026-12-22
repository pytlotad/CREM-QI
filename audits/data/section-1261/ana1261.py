# Audit 1261: kappa0 of track-1116 1S / 2S (RCAN 1, C 137) with Darwin partner fields (DFLD 1, XRET 0) vs LW (1245) and canonical Darwin (1241).
# Reading as ana1245 (rdn), target Sommerfeld(mu) + BG; kappa = q C^2; 1S D0 = 2 D(k4) - D(k8), 2S D0 = 2 D(k2) - D(k4).
import os, math, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS -- reassigned here
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137
def rdn(path, n):   # as ana1245
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, Jr=c['Jr'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
def tgt(n):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (n - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
KD = {1: -0.744132, 2: -0.685797}; RLW = {1: 0.3880, 2: 0.0304}; SLW = {1: 0.1651, 2: -0.3646}   # 1241; 1245 out/ana1245.txt
F = {(1, 'a'): 'D1k4', (1, 'b'): 'D1k8', (2, 'a'): 'D2k2', (2, 'b'): 'D2k4'}
V, ok = {}, {}
for (n, ab), nm in F.items():
    R = rdn(os.path.join(RUNS, nm + '.txt'), n); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1]); V[n, ab] = av(R, 'D', *WL); T = tgt(n)
    jl = float(R['J'][u].mean() - n); jr = float(R['Jr'][u].mean() - (n - .5)); ok[n, ab] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  {nm}: END bez STOP {R["ok"]}, J - n {jl:+.3e}, J_r - (n - 1/2) {jr:+.3e}; D {V[n, ab]:+.4f} MHz, D - T {V[n, ab] - T:+.4f}, kappa {(V[n, ab] - T) / T * Cv ** 2:+.4f}')
P(f"V (4 biegi poprawne): {'TAK' if all(ok.values()) else 'NIE'}")
K0 = {}
for n in (1, 2):
    T = tgt(n); D0 = 2 * V[n, 'a'] - V[n, 'b']; K0[n] = (D0 - T) / T * Cv ** 2
    P(f'  {n}S: kappa0 Darwin-pola {K0[n]:+.4f} (D0 - T {D0 - T:+.4f} MHz), reszta {K0[n] - KD[n]:+.4f} (LW {RLW[n]:+.4f}); nachylenie D(KAPPA) {V[n, "b"] - V[n, "a"]:+.4f} MHz (LW {SLW[n]:+.4f})')
r = K0[1] - KD[1]; v = 'pola LW' if abs(r) <= .10 else ('Darwin' if abs(r - RLW[1]) <= .10 else 'posrednie')
P(f'H1261 (GLOWNA, 1S): r_D {r:+.4f} -> {v}')
e = K0[2] - KD[2]; P(f"H1261c (2S): kappa0 {K0[2]:+.4f} wobec {KD[2]:+.4f}, roznica {e:+.4f} -> {'TAK' if abs(e) <= .10 else 'NIE'}")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps (F = 0 = F = 1) z konstrukcji')
open(os.path.join(DD, 'out', 'ana1261.txt'), 'w').write('\n'.join(OUT) + '\n')
