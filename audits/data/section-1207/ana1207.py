# Audit 1207: rules H1207h, k, s, n (prereg1207.txt).  Ps 1S (1, 1/2) without spin in track 1116 (new runs) and 2S (2, 1/2) from 1204 (ZP_k2)
# replace the dynamic S levels of line 923 (R00 at H from ../section-930/out/ana930.txt) in the 1S - 2S line of 963 (POST HOC 2, literal from
# ../section-963/out/ana963.txt) and of 930 (H, report): nu_new = nu_old - s^2 HA [R00(2S) - R00(1S)] + [D(2S) - D(1S)].
# Level reading = ana1112 rd with the lock slope mu / n^3 (ana1112 hard-codes mu / 8, i.e. n = 2); checked on 1204 ZP_k2 (must give -18137.9129).
import os, re, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0
pr = lambda t: print(t, flush=True)
def P(t): OUT.append(t); pr(t)
mu = 0.5; MT = 2.0; MHZ = 4.135667696e-3; WL = (1e5, 2e5); WE = (5e3, 2e4)
def rdn(path, n, L0):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], J=J, x=c['L'] - c['Lcm'] - L0, D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), ok=c['ok'])
fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5)
def tgt(n): f = fr(n - mpf(1) / 2, mpf(1) / 2); return float(mu * 137 ** 2 * (f - 1) + mpf(mu) / (2 * n * n)) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * 137 ** 2) * HA
T1, T2 = tgt(1), tgt(2); P(f'cele Sommerfeld(mu) + BG: 1S {T1:+.4f} MHz, 2S {T2:+.4f} MHz')
S1204 = os.environ.get('S1204', '/tmp/claude-1000/s/069245006898/scratchpad/u1207')
if not os.path.exists(os.path.join(S1204, 'runs', 'ZP_k2.txt')):
    os.makedirs(S1204, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1204', 'runs', 'runs1204.tar.xz')) as tf: tf.extractall(S1204, members=[m for m in tf.getmembers() if os.path.basename(m.name) == 'ZP_k2.txt'], filter='data')
r2 = rdn(os.path.join(S1204, 'runs', 'ZP_k2.txt'), 2, .5); D2 = av(r2, 'D', *WL)
P(f"kontrola odczytu (1204 ZP_k2, n 2): D {D2:+.4f} MHz (ana1204: -18137.9129) {'zgodne' if abs(D2 + 18137.9129) < 1e-3 else 'NIEZGODNE'}; Q {D2 / T2:.6f}")
V = {}; ok = {}
for kn in ('k4', 'k8'):
    r = rdn(os.path.join(RUNS, f'S1_ZP_{kn}.txt'), 1, .5); u = (r['t'] >= WL[0]) & (r['t'] <= WL[1]); jl = float(r['J'][u].mean() - 1); x = av(r, 'x', *WL)
    dL, dE = av(r, 'D', *WL), av(r, 'D', *WE); V[kn] = dL; ok[kn] = r['ok'] and abs(jl) <= 1e-4 and abs(x) <= 1e-3
    P(f"  1S {kn}: END bez STOP {r['ok']}, J - 1 {jl:+.3e}, x {x:+.3e}; D wczesne {dE:+.4f} (Q {dE / T1:.6f}), pozne {dL:+.4f} MHz (Q {dL / T1:.6f}), D - T {dL - T1:+.4f} MHz ({(dL - T1) * MHZ:+.3e} ueV)")
P(f"H1207h: {'TAK' if all(ok.values()) else 'NIE'} (k4 {ok['k4']}, k8 {ok['k8']})")
qk = (V['k8'] - V['k4']) / T1; P(f"H1207k: {'TAK' if abs(qk) <= .01 else 'NIE'} (Q(k8) - Q(k4) {qk:+.2e}, prog 0,01)")
q1 = V['k4'] / T1; P(f"H1207s: {'TAK' if abs(q1 - 1) <= 1e-3 else 'NIE'} (1S Q {q1:.6f}, prog |Q - 1| <= 1e-3)")
t30 = open(os.path.join(DD, '..', 'section-930', 'out', 'ana930.txt')).read(); t63 = open(os.path.join(DD, '..', 'section-963', 'out', 'ana963.txt')).read()
R00 = lambda ch, n: float(re.search(rf'^\s+H\s+{ch} \({n}, 1/2\):.*R00 ([-+0-9.e]+)', t30, re.M).group(1)) * HA
L30 = {ch: float(re.search(rf'P {ch} H\s+: ([0-9,.]+) MHz', t30).group(1).replace(',', '')) for ch in ('pPs', 'oPs')}
L63 = {ch: float(re.search(rf'{ch} dynamika \(h_K: kontakt \+ anihilacja\): ([0-9,.]+) MHz', t63).group(1).replace(',', '')) for ch in ('pPs', 'oPs')}
FEE, SF = 1233607216.4, 3.2; new = {}
P('== linia 1S - 2S: czesc bez spinu linii 923 (R00 przy H, 930) -> tor 1116 ==')
for ch in ('pPs', 'oPs'):
    o1, o2 = R00(ch, 1), R00(ch, 2); dl = (D2 - V['k4']) - (o2 - o1)
    P(f'  {ch}: linia 923 1S {o1:+.3f} (Q {o1 / T1:.5f}), 2S {o2:+.3f} (Q {o2 / T2:.5f}), 2S - 1S {o2 - o1:+.3f} MHz; tor 1116 2S - 1S {D2 - V["k4"]:+.3f} MHz; poprawka linii {dl:+.3f} MHz')
    for lab, base in (('963 (POST HOC 2)', L63[ch]), ('930 (H, import U)', L30[ch])):
        v = base + dl; new[(ch, lab)] = v
        s_ = f'    {lab}: {base:,.3f} -> {v:,.3f} MHz = {299792458e-6 * 1e9 / v:.6f} nm = {v * 4.135667696e-9:.8f} eV'
        if ch == 'oPs': s_ += f'; wobec Fee 1993 {base - FEE:+.3f} -> {v - FEE:+.3f} MHz ({(v - FEE) / FEE:+.3e}, {(v - FEE) / SF:+.0f} sigma, {(v - FEE) * MHZ:+.4f} ueV)'
        P(s_)
a, b = abs(L63['oPs'] - FEE), abs(new[('oPs', '963 (POST HOC 2)')] - FEE)
P(f"H1207n (GLOWNA): {'TAK' if b < a else 'NIE'} (o-Ps 963: |blad| {a:.3f} -> {b:.3f} MHz)")
P('kanaly: biegi bez spinu (p-Ps = o-Ps z konstrukcji); linie p-Ps / o-Ps roznia sie czescia spinowa z 963 i R00 linii 923; p-Ps bez pomiaru 1S - 2S (raport)')
open(os.path.join(DD, 'out', 'ana1207.txt'), 'w').write('\n'.join(OUT) + '\n')
