# Audit 1205: rules H1205h, k, p, a, n (prereg1205.txt).  Ps n = 2 S - P without spin in track 1116 (S: 1204 ZP, P: 1205 P_ZP) replaces
# part A of the 1201 decomposition (965, line 923); B, C and the spin parts stay from ../section-1201/out/ana1201.txt; nu_J (o-Ps) vs measurements.
# Level reading as ana1204 (1112), D in MHz at C = 137 scaled by s^2 (HA of ana1097).  ENV: S1204 = dir with unpacked 1204 runs (default: unpack).
import os, re, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0   # 1205: exec of ana1112 overwrites RUNS
pr = lambda t: print(t, flush=True)
def P(t): OUT.append(t); pr(t)
S1204 = os.environ.get('S1204', '/tmp/claude-1000/s/069245006898/scratchpad/u1204')
if not os.path.exists(os.path.join(S1204, 'runs', 'ZP_k2.txt')):
    os.makedirs(S1204, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1204', 'runs', 'runs1204.tar.xz')) as tf: tf.extractall(S1204, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('ZP_k2.txt', 'ZP_k4.txt')], filter='data')
MHZ = 4.135667696e-3; fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5); mu = 0.5; MT = 2.0; WL = (1e5, 2e5); WE = (5e3, 2e4)
def tgt(Jr, L): f = fr(Jr, L); return float(mu * 137 ** 2 * (f - 1) + mpf(mu) / 8) * HA, float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * 137 ** 2) * HA
LS, BS = tgt(mpf(3) / 2, mpf(1) / 2); LP, BP = tgt(mpf(1) / 2, mpf(3) / 2); TS, TP = LS + BS, LP + BP
P(f'cele (MHz): S (2, 1/2) Sommerfeld(mu) {LS:+.4f} + BG {BS:+.4f} = {TS:+.4f}; P (2, 3/2) {LP:+.4f} + BG {BP:+.4f} = {TP:+.4f}; A z celu {TS - TP:+.4f}')
V = {}; ok = {}
for lab, fn, L0, T in [(f'S {k}', os.path.join(S1204, 'runs', f'ZP_{k}.txt'), .5, TS) for k in ('k2', 'k4')] + [(f'P {k}', os.path.join(RUNS, f'P_ZP_{k}.txt'), 1.5, TP) for k in ('k2', 'k4')]:
    c = cols(fn); R = rd(fn, L0, 1); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = (c['t'] >= WL[0]) & (c['t'] <= WL[1])
    jl = float(J[u].mean() - 2); x = av(R, 'x', *WL); dL = av(R, 'D', *WL); dE = av(R, 'D', *WE); V[lab] = dL; ok[lab] = R['ok'] and abs(jl) <= 1e-4 and abs(x) <= 1e-3
    P(f'  {lab}: END bez STOP {R["ok"]}, J - 2 {jl:+.3e}, x {x:+.3e}; D wczesne {dE:+.4f} (Q {dE / T:.6f}), pozne {dL:+.4f} MHz (Q {dL / T:.6f}), D - T {dL - T:+.4f} MHz ({(dL - T) * MHZ:+.3e} ueV)')
P(f"H1205h: {'TAK' if ok['P k2'] and ok['P k4'] else 'NIE'} (P k2 {ok['P k2']}, P k4 {ok['P k4']})")
qk = (V['P k4'] - V['P k2']) / TP; P(f"H1205k: {'TAK' if abs(qk) <= .01 else 'NIE'} (Q(k4) - Q(k2) P {qk:+.2e}, prog 0,01)")
qp = V['P k2'] / TP; P(f"H1205p: {'TAK' if abs(qp - 1) <= 1e-3 else 'NIE'} (P Q {qp:.6f}, prog |Q - 1| <= 1e-3)")
An = V['S k2'] - V['P k2']; P(f"H1205a: {'TAK' if abs(An - (TS - TP)) <= 10 else 'NIE'} (A tor 1116 {An:+.4f} MHz wobec celu {TS - TP:+.4f}, roznica {An - (TS - TP):+.4f}; prog 10 MHz; k4: {V['S k4'] - V['P k4']:+.4f})")
t = open(os.path.join(DD, '..', 'section-1201', 'out', 'ana1201.txt')).read(); g = lambda rx: float(re.search(rx, t).group(1))
A0, B0, C0 = g(r'A \(S - P orbitalnie, bez faz\) ([-+0-9.]+)'), g(r'B \(Darwin 2S, DARW\) ([-+0-9.]+)'), g(r'C \(kontakt \+ anihilacja 2S\) ([-+0-9.]+)')
SP = {j: g(rf'nu{j}: baza - spin ([-+0-9.]+)') for j in (2, 1, 0)}
MEAS = {2: (8627.94, .95, 'Sheldon et al., PRL 131, 043001 (2023)'), 1: (13012.42, 1.68, 'Hagena et al., PRL 71, 2887 (1993)'), 0: (18501.02, .61, 'Gurung et al., PRL 125, 073002 (2020)')}
OLD = {j: A0 + B0 + C0 - SP[j] - MEAS[j][0] for j in (2, 1, 0)}; base = An + B0 + C0
P(f'== nu_J o-Ps (2^3S1 - 2^3P_J): baza = A (tor 1116) {An:+.3f} + B {B0:+.3f} + C {C0:+.3f} = {base:+.3f} MHz (1201: A {A0:+.3f}, baza {A0 + B0 + C0:+.3f}) ==')
red = {}
for j in (2, 1, 0):
    nu = base - SP[j]; m, sg, ref = MEAS[j]; d = nu - m; red[j] = 1 - abs(d) / abs(OLD[j])
    P(f'  nu{j}: {nu:+.3f} MHz = {299792.458 / nu:.4f} mm = {nu * MHZ:.4f} ueV wobec {m}({sg}) {ref}: model - pomiar {d:+.3f} MHz ({d / m:+.4f}, {d / sg:+.0f} sigma); w 1201 {OLD[j]:+.3f}; |bledu| mniej o {100 * red[j]:.1f} %')
P(f"H1205n (GLOWNA): {'TAK' if red[2] >= .8 and red[1] >= .8 else 'NIE'} (nu2 {100 * red[2]:.1f} %, nu1 {100 * red[1]:.1f} %, prog 80 %; nu0 raport {100 * red[0]:+.1f} %)")
P('kanaly: biegi bez spinu (p-Ps = o-Ps z konstrukcji); nu_J to przejscia o-Ps; p-Ps 2^1S0 - 2^1P1: brak skladnikow w 965, nie liczone')
os.makedirs(os.path.join(DD, 'out'), exist_ok=True); open(os.path.join(DD, 'out', 'ana1205.txt'), 'w').write('\n'.join(OUT) + '\n')
