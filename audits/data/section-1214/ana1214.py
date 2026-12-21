# Audit 1214: rules H1214h, k, v, s (prereg1214.txt; H1214i is printed by runs/all.sh).  Spin part of Ps 2^3P_J in track 1116 (local1214, planar
# spins UP / DN / AP on the (2, 3/2) orbit) against the spinless reference P_ZP of 1205 on the same orbit: E = HA (EJs - cm), averaged over WL
# (same orbit -> energy at own J is allowed, lesson 1068).  SO = (UP - DN)/2, T0 = (UP + DN)/2; nu_J = base(1205) - [cos th_J SO + T0 (1 - 3/2 sin^2 th_J)].
# ENV: RUNS (default out/runs), R1205 (unpacked 1205 reference runs; default: unpack to scratchpad), WL0 / WL1 (window, default 1e5 / 2e5).
import os, re, math, tarfile, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0   # exec overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MHZ = 4.135667696e-3; WL = (float(os.environ.get('WL0', 1e5)), float(os.environ.get('WL1', 2e5)))
R1205 = os.environ.get('R1205', '/tmp/claude-1000/s/069245006898/scratchpad/u1205')
if not os.path.exists(os.path.join(R1205, 'runs', 'P_ZP_k2.txt')):
    os.makedirs(R1205, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1205', 'runs', 'runs1205.tar.xz')) as tf: tf.extractall(R1205, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('P_ZP_k2.txt', 'P_ZP_k4.txt')], filter='data')
def lev(fn):
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / 8; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); R = dict(t=c['t'], E=HA * (c['EJs'] - cm), J=J, x=c['L'] - c['Lcm'] - 1.5, Ph=c['Phi1'] + c['Phi2'])
    u = (c['t'] >= WL[0]) & (c['t'] <= WL[1]); return dict(E=av(R, 'E', *WL), J=float(J[u].mean()), x=av(R, 'x', *WL), ok=c['ok'], m1=c['m1'])
ref = {k: lev(os.path.join(R1205, 'runs', f'P_ZP_{k}.txt')) for k in ('k2', 'k4')}; run = {n: lev(os.path.join(RUNS, n + '.txt')) for n in ('UP_k2', 'DN_k2', 'UP_k4', 'AP_k2')}
okh = True
for n, r in run.items():
    k = n[-2:]; sp = r['E'] - ref[k]['E']; dJ = r['J'] - ref[k]['J']; r['sp'] = sp; h = r['ok'] and abs(r['J'] - 2) <= 1e-4 and abs(r['x']) <= 1e-3; okh &= h
    P(f"  {n}: END bez STOP {r['ok']}, J - 2 {r['J'] - 2:+.3e}, x {r['x']:+.3e}; spin = E - E(P_ZP_{k}) {sp:+.3f} MHz = {sp * MHZ:+.4f} ueV; z dJ (mu/n^3) {HA * mu / 8 * dJ:+.3f} MHz")
P(f"H1214h: {'TAK' if okh else 'NIE'}")
WE = (2e4, 5e4); e = {}
for n in ('UP_k2', 'UP_k4'):
    k = n[-2:]; g = lambda fn: (lambda c: (lambda R: av(R, 'E', *WE))(dict(t=c['t'], E=HA * c['EJs'])))(cols(fn)); e[n] = g(os.path.join(RUNS, n + '.txt')) - g(os.path.join(R1205, 'runs', f'P_ZP_{k}.txt'))
P(f"  raport dochodzenia: spin UP w oknie 2-5e4 (bez cm) k2 {e['UP_k2']:+.3f}, k4 {e['UP_k4']:+.3f} MHz; w oknie WL k2 {run['UP_k2']['sp']:+.3f}, k4 {run['UP_k4']['sp']:+.3f}")
qk = (run['UP_k4']['sp'] - run['UP_k2']['sp']) / run['UP_k2']['sp']; P(f"H1214k: {'TAK' if abs(qk) <= .01 else 'NIE'} (UP k4 / k2 - 1 = {qk:+.2e}, prog 0,01)")
t = open(os.path.join(DD, '..', 'section-964', 'out', 'ana964.txt')).read(); SO9 = float(re.search(r'bez tensora ([-+0-9.]+)\)', t).group(1)); T9 = float(re.search(r'tensor ([-+0-9.]+) MHz', t).group(1))
t = open(os.path.join(DD, '..', 'section-1201', 'out', 'ana1201.txt')).read(); S65 = {j: float(re.search(rf'nu{j}: baza - spin ([-+0-9.]+)', t).group(1)) for j in (2, 1, 0)}
CT = {2: .5, 1: -.5, 0: -1.}; f = lambda SO, T0, j: CT[j] * SO + T0 * (1 - 1.5 * (1 - CT[j] ** 2))
dv = max(abs(f(SO9, T9, j) - S65[j]) for j in CT); P(f"H1214v: {'TAK' if dv <= 2 else 'NIE'} (wzor modelu wektorowego z liczb 964 (SO {SO9:+.3f}, T0 {T9:+.3f}) wobec spin_J 965: max |roznica| {dv:.3f} MHz, prog 2)")
SO = (run['UP_k2']['sp'] - run['DN_k2']['sp']) / 2; T0 = (run['UP_k2']['sp'] + run['DN_k2']['sp']) / 2
P(f'  tor 1116: SO x 9/8 {SO:+.3f} MHz (linia 923: {SO9:+.3f}, stosunek {SO / SO9:.5f}); tensor T0 {T0:+.3f} MHz (linia 923: {T9:+.3f}, stosunek {T0 / T9:.5f})')
P(f"H1214s (GLOWNA): {'TAK' if abs(SO / SO9 - 1) <= .02 and abs(T0 / T9 - 1) <= .02 else 'NIE'} (prog 2 %)")
t = open(os.path.join(DD, '..', 'section-1205', 'out', 'ana1205.txt')).read(); base = float(re.search(r'baza = .* = ([-+0-9.]+) MHz \(1201', t).group(1))
MEAS = {2: (8627.94, .95, 'Sheldon i in. 2023'), 1: (13012.42, 1.68, 'Hagena i in. 1993'), 0: (18501.02, .61, 'Gurung i in. 2020')}
P(f'== nu_J o-Ps (2^3S1 - 2^3P_J), baza 1205 {base:+.3f} MHz, spin z toru 1116 (B, C nadal z linii 923) ==')
for j in (2, 1, 0):
    sj = f(SO, T0, j); nu = base - sj; o = base - S65[j]; m, sg, rf = MEAS[j]; d = nu - m
    P(f'  nu{j}: spin {sj:+.3f} (1205: {S65[j]:+.3f}); nu {nu:+.3f} MHz = {299792.458 / nu:.4f} mm = {nu * MHZ:.4f} ueV; wobec {m}({sg}) {rf}: {d:+.3f} MHz ({d / m:+.4f}, {d / sg:+.0f} sigma); w 1205 {o - m:+.3f}')
ap = run['AP_k2']['sp']; P(f'  raport AP (+1/2, -1/2, momenty rownolegle, iloczyn M_S = 0, nie singlet): spin {ap:+.3f} MHz wobec 1212 (a) z <r^-3> QM +457.279 MHz (stosunek {ap / 457.279:.5f}) i -T0 {-T0:+.3f}')
P('kanaly: o-Ps -- biegi UP / DN (tryplet M_S = +-1), linie nu_J; p-Ps -- 2^1P1 regula singletu (import, 1211-1213), AP tylko raport')
os.makedirs(os.path.join(DD, 'out'), exist_ok=True)
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1214.txt'), 'w').write('\n'.join(OUT) + '\n')
