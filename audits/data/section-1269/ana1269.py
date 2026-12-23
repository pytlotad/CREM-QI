# Audit 1269: kappa of spinless Ps 2P (orbit (2, 3/2)) of track 1116 with the canonical chi clock (RCAN 1) after the J-reading fix of 1263
# (J' = J - (L_can - L_kin)(dtheta - 2pi)/2pi, L_can - L_kin = (L/mu)(mu/n^2)/(4C^2)); KAPPA points k1, k8 (new) + k2, k4 (1248).
# Reading as ana1248 (rdn) / ana1265 (rdD); target T = Sommerfeld(mu) + BG as ana1248; Darwin kappa_D,kan from dar1248.json.
import os, math, json, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec of ana1112 overwrites D, RUNS -- reassigned here
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137; n = 2; L0 = 1.5; EV = 4.135667696e-3
dLc = (L0 / mu) * (mu / n ** 2) / (4 * Cv ** 2)
def rdn(path, fix):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3
    if fix: J = J - dLc * c['dtheta-2pi'] / (2 * math.pi)
    dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, Jr=c['Jr'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
a = 1 / mpf(Cv); f = (1 + a ** 2 / (mpf(1) / 2 + ms(mpf(9) / 4 - a ** 2)) ** 2) ** mpf(-.5)
T = float(mu * mpf(Cv) ** 2 * (f - 1) + mpf(mu) / 8) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mpf(Cv) ** 2) * HA
kD = json.load(open(os.path.join(DD, '..', 'section-1248', 'out', 'dar1248.json')))['kD137']
kap = lambda v: (v - T) / T * Cv ** 2
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1269'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(DD, '..', 'section-1248', 'runs', 'runs1248.tar.xz')) as tf:
    tf.extractall(tmp, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('PCk2.txt', 'PCk4.txt')], filter='data')
def find(nm): return [os.path.join(a_, nm) for a_, _, f_ in os.walk(tmp) if nm in f_][0]
F = {1: os.path.join(RUNS, 'PCk1.txt'), 2: find('PCk2.txt'), 4: find('PCk4.txt'), 8: os.path.join(RUNS, 'PCk8.txt')}
Dv, Dn, ok, hw = {}, {}, {}, {}
for k, fn in F.items():
    R0, R = rdn(fn, False), rdn(fn, True); u = (R['t'] >= WL[0]) & (R['t'] <= WL[1])
    Dv[k], Dn[k] = av(R0, 'D', *WL), av(R, 'D', *WL); hw[k] = av(R, 'D', 1.5e5, WL[1]) - av(R, 'D', WL[0], 1.5e5)
    jl = float(R['J'][u].mean() - n); jr = float(R['Jr'][u].mean() - .5); ok[k] = R['ok'] and abs(jl) <= 1e-4 and abs(jr) <= 1e-5
    P(f'  2P k{k}: END bez STOP {R["ok"]}, J\' - 2 {jl:+.3e}, J_r - 1/2 {jr:+.3e}; D bez poprawki {Dv[k]:+.4f}, z poprawka J {Dn[k]:+.4f} MHz '
      f'(dD {Dn[k] - Dv[k]:+.4f}); D - T {Dn[k] - T:+.4f} MHz = {(Dn[k] - T) * EV * 1e3:+.2e} ueV, kappa {kap(Dn[k]):+.4f}; polokna (2. - 1.) {hw[k]:+.4f} MHz')
P(f"V (nowe biegi k1, k8 poprawne): {'TAK' if ok[1] and ok[8] else 'NIE'}")
v0 = max(abs(Dv[2] + 3535.7636), abs(Dv[4] + 3535.8407), abs(Dn[2] + 3535.7405), abs(Dn[4] + 3535.8188))
P(f"V0 (czytnik: k2, k4 wobec ana1248 / ana1265): max {v0:.1e} MHz -> {'TAK' if v0 <= 1e-3 else 'NIE'}")
# main: linear k2-k4 extrapolation with the J fix (as 1248)
K0 = kap(2 * Dn[2] - Dn[4]); K0old = kap(2 * Dv[2] - Dv[4]); r = K0 - kD
P(f"  kappa0 (k2-k4, z poprawka J) {K0:+.4f} (bez poprawki {K0old:+.4f}); Darwin kan. {kD:+.4f}; reszta {r:+.4f} = {r * T / Cv ** 2:+.4f} MHz")
P(f"H1269 (GLOWNA): {'Darwin kanoniczny' if abs(r) <= .10 else ('poza' if abs(r) > .25 else 'posrednie')}")
# linearity: k1 vs the k2-k4 line; curvature needed to bring kappa0 to Darwin
dev1 = Dn[1] - (1.5 * Dn[2] - .5 * Dn[4]); d0 = (T * (1 + kD / Cv ** 2)) - (2 * Dn[2] - Dn[4]); need1 = d0 * 3 / 8
P(f"  k1 od prostej k2-k4: {dev1:+.4f} MHz; krzywizna potrzebna do Darwina (parabola przez k2, k4 z D0 = Darwin): {need1:+.4f} MHz")
if abs(dev1) <= .25 * abs(need1): vl = 'liniowe'
elif dev1 * need1 > 0 and abs(dev1) >= .5 * abs(need1): vl = 'krzywizna istotna'
else: vl = 'posrednie'
P(f'H1269l: {vl}')
ks = np.array([1., 2., 4.]); c3 = np.polyfit(ks, [Dn[k] for k in (1, 2, 4)], 2); K0q = kap(c3[2]); p8 = np.polyval(c3, 8.)
P(f"  parabola k1-k2-k4: kappa0 {K0q:+.4f} (reszta {K0q - kD:+.4f}); kontrola k8: bieg {Dn[8]:+.4f}, parabola {p8:+.4f} MHz (roznica {Dn[8] - p8:+.4f})")
c1 = np.polyfit([1., 2.], [Dn[1], Dn[2]], 1); K01 = kap(c1[1])
c4 = np.polyfit([1., 2., 4., 8.], [Dn[k] for k in (1, 2, 4, 8)], 2); K04 = kap(c4[2])
P(f"  RAPORT: prosta k1-k2 kappa0 {K01:+.4f} (reszta {K01 - kD:+.4f}); parabola k1-k8 (4 pkt) kappa0 {K04:+.4f} (reszta {K04 - kD:+.4f})")
P('kanaly: biegi bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1269.txt'), 'w').write('\n'.join(OUT) + '\n')
