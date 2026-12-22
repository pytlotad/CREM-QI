# Audit 1249: scale a of the S shift runs of track 1116 (1229: a = (S - LO - curvature) / LO, S = E(B1_k4) - E(S1_ZP_k4), C 137) with the
# canonical chi clock (RCAN 1): S_can = E(BC) - E(C1 of 1244).  Reading lev as ana1230 / ana1217 (copied).
import os, re, math, tarfile, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.path.join(D, 'out', 'runs'); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0   # exec overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; n = 1; WL = (1e5, 2e5)
def lev(fn):   # as ana1230
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); R = dict(t=c['t'], E=HA * (c['EJs'] - cm), x=c['L'] - c['Lcm'] - .5)
    u = (c['t'] >= WL[0]) & (c['t'] <= WL[1]); ls = open(fn).read().splitlines(); nc = [l for l in ls if l.startswith('# 947 contacts')]
    ok = any(l.startswith('# END') for l in ls[-3:]) and not any('STOP' in l for l in ls)
    return dict(E=av(R, 'E', *WL), J=float(J[u].mean()), Jr=float(c['Jr'][u].mean()), x=av(R, 'x', *WL), ok=ok, con=nc[0].split()[3:6:2] if nc else None)
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1249'; os.makedirs(tmp, exist_ok=True)
for sec, nm in ((1207, 'S1_ZP_k4.txt'), (1217, 'B1_k4.txt'), (1244, 'C1.txt')):
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) == nm], filter='data')
def find(sec, nm): return [os.path.join(a_, nm) for a_, _, f_ in os.walk(os.path.join(tmp, str(sec))) if nm in f_][0]
X = 7.2973525693e-3 ** 4 * 1.2355899662e20 / 1e6; T = 8 * 3 / 96 * X; cur = -1.5 * n ** 2 / (HA * mu) * T * T; FER = 8.658e-5   # as ana1230 (f = 1); Ferrell (1229)
A = {}
for ck, z, b in (('kin', find(1207, 'S1_ZP_k4.txt'), find(1217, 'B1_k4.txt')), ('can', find(1244, 'C1.txt'), os.path.join(RUNS, 'BC.txt'))):
    rz, rb = lev(z), lev(b); S = rb['E'] - rz['E']; A[ck] = (S - T - cur) / T
    P(f"  chi {ck}: Z J - 1 {rz['J'] - n:+.3e}, J_r - 1/2 {rz['Jr'] - .5:+.3e}; B J - 1 {rb['J'] - n:+.3e}, J_r - 1/2 {rb['Jr'] - .5:+.3e}, x {rb['x']:+.3e}, kontakty / zdarzenia {rb['con']}, END {rb['ok']}")
    P(f"     S {S:+.4f} MHz, LO {T:+.4f}, nadwyzka {S - T:+.4f}, krzywizna {cur:+.4f}; a {A[ck]:+.4e} (a C^2 {A[ck] * 137 ** 2:+.4f})")
    if ck == 'can': rbc = rb
v1 = rbc['ok'] and abs(rbc['J'] - n) <= 1e-4 and abs(rbc['Jr'] - .5) <= 1e-5 and abs(rbc['x']) <= 1e-3 and rbc['con'] and rbc['con'][0] == rbc['con'][1]
P(f"V1 (bieg BC poprawny): {'TAK' if v1 else 'NIE'};  V2 (a mech. odtworzone z 1229 1,9333e-4): {'TAK' if abs(A['kin'] / 1.9333e-4 - 1) <= 1e-3 else 'NIE'}")
rho = A['can'] / A['kin']
cls = 'niezalezna od zegara' if .9 <= rho <= 1.1 else ('w duzej czesci definicja blokady' if abs(rho) <= .6 else 'posrednie / inna')
P(f"H1249 (GLOWNA): rho = a_kan / a_mech = {rho:.4f} -> {cls}")
P(f"  raport: a_kan / pochodna relatywistyczna LO (Ferrell, 8,658e-5) = {A['can'] / FER:.4f}; a_mech / Ferrell = {A['kin'] / FER:.4f}")
P('kanaly: bieg bez spinu (B, Darwin) -- p-Ps = o-Ps z konstrukcji; skala a wspolna dla O i B (1229)')
open(os.path.join(DD, 'out', 'ana1249.txt'), 'w').write('\n'.join(OUT) + '\n')
