# Audit 1263: track-1116 residual (1261 Darwin-field runs) after correcting the precession term of the cycle J: canonical L_can instead of the kinetic Lc.
# J' = J - (L_can - (L - Lcm)) (dtheta-2pi)/2pi, L_can of each run from section-1262/out/ana1262.txt (Pair torus of the run).
import os, re, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD   # exec of ana1112 overwrites D, RUNS -- reassigned here
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1263'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(DD, '..', 'section-1261', 'runs', 'runs1261.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if m.name.endswith('.txt')], filter='data')
def find(nm): return [os.path.join(a, nm) for a, _, f in os.walk(tmp) if nm in f][0]
LC = {m.group(1): 0.5 + float(m.group(2)) for m in re.finditer(r'(D\d k\d|D\dk\d): .*?L_can - 1/2 torusu ([-+0-9.e]+)', open(os.path.join(DD, '..', 'section-1262', 'out', 'ana1262.txt')).read())}
assert sorted(LC) == ['D1k4', 'D1k8', 'D2k2', 'D2k4'], LC
def tgt(n):
    a = 1 / mpf(Cv); f = (1 + a ** 2 / (n - mpf(1) / 2 + ms(mpf(1) / 4 - a ** 2)) ** 2) ** mpf(-.5)
    return float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
def rdn(path, n, Lcan):   # as ana1245 / ana1261, plus the corrected J'
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); dj = -(Lcan - (c['L'] - c['Lcm'])) * c['dtheta-2pi'] / (2 * math.pi); Jp = J + dj
    Dof = lambda JJ: HA * (c['EJs'] + mu / (2 * JJ * JJ) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm)
    return dict(t=c['t'], D=Dof(J), Dp=Dof(Jp), dj=dj, th=c['dtheta-2pi'])
KD = {1: -0.744132, 2: -0.685797}; F = {(1, 'a'): 'D1k4', (1, 'b'): 'D1k8', (2, 'a'): 'D2k2', (2, 'b'): 'D2k4'}; V = {}
for (n, ab), nm in F.items():
    R = rdn(find(nm + '.txt'), n, LC[nm]); T = tgt(n); kk = lambda x: (x - T) / T * Cv ** 2
    V[n, ab] = (av(R, 'D', *WL), av(R, 'Dp', *WL))
    P(f'  {nm}: L_can - 1/2 {LC[nm] - .5:+.3e}, dtheta-2pi {av(R, "th", *WL):.6e}, delta J {av(R, "dj", *WL):+.4e}; kappa {kk(V[n, ab][0]):+.4f} -> {kk(V[n, ab][1]):+.4f} (delta {kk(V[n, ab][1]) - kk(V[n, ab][0]):+.4f})')
K0 = {}
for n in (1, 2):
    T = tgt(n); K0[n] = [((2 * V[n, 'a'][i] - V[n, 'b'][i]) - T) / T * Cv ** 2 for i in (0, 1)]
    P(f'  {n}S KAPPA -> 0: kappa0 {K0[n][0]:+.4f} -> {K0[n][1]:+.4f}; reszta {K0[n][0] - KD[n]:+.4f} -> {K0[n][1] - KD[n]:+.4f} (D0\' - T {2 * V[n, "a"][1] - V[n, "b"][1] - T:+.4f} MHz)')
r = K0[1][1] - KD[1]; v = 'J' if abs(r) <= .05 else ('nie J' if abs(r - .385) <= .05 else 'czesciowo')
P(f'H1263 (GLOWNA, 1S): r\' {r:+.4f} -> {v}')
e = K0[2][1] - KD[2]; P(f"H1263k (2S): kappa0' {K0[2][1]:+.4f} wobec {KD[2]:+.4f}, roznica {e:+.4f} -> {'TAK' if abs(e) <= .10 else 'NIE'}")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps (F = 0 = F = 1) z konstrukcji')
open(os.path.join(DD, 'out', 'ana1263.txt'), 'w').write('\n'.join(OUT) + '\n')
