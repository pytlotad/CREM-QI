# Audit 1272: the J-reading fix of 1263 (J' = J - (L_can - L_kin)(dtheta - 2pi)/2pi) applied to the hydrogen 2P line of track 1116
# (runs 1163 group C, U0 1e-8, the line quoted in 1173).  The program's canonical action adds only the Darwin term (local1159.cpp 344), so
# L_can - L_kin = sum_i r_i x dL_D/dv_i = (mu/M) <v_t>/C^2 = (mu/M) L/(n^2 C^2) in the CM frame (m1 = m2: L/(4 n^2 C^2), the form of 1263/1264).
# Line as ana1163.py: ln = D(P) - D(N) - DIR[2] - pr(P) + pr(N), window 3e5 - 1e6.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD   # exec of ana1112 overwrites D, RUNS -- reassigned here
def P(t): OUT.append(t); print(t, flush=True)
MP = 1836.15267343; MT = MP + 1; muM = MP / MT ** 2; n = 2; LW = (3e5, 1e6); MHZ = 4.135667696e-3; Cv = 137.0
assert abs(muM - mu / MT) < 1e-15
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1272'; os.makedirs(tmp, exist_ok=True)
NM = ['CP_F0.txt', 'CN_F0.txt', 'CP_F1.txt', 'CN_F1.txt']
with tarfile.open(os.path.join(DD, '..', 'section-1163', 'runs', 'runs1163.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if os.path.basename(m.name) in NM], filter='data')
def fnd(nm): return [os.path.join(a, nm) for a, _, f in os.walk(tmp) if nm in f][0]
def rdJ(path, L0, fix):   # = ana1112 rd(path, L0, 1), optionally with J' (kinetic -> canonical L in the precession term)
    c = cols(path); q = c['dtheta-2pi'] / (2 * math.pi); J = c['J_tot'] + c['Lcm'] * q
    dL = muM * L0 / (n ** 2 * Cv ** 2)
    if fix: J = J - dL * q
    b = slice(2, 22); k = mu / 8; dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), pr=PR(2, L0, c['m1']), ok=c['ok'], q=float(q.mean()), dL=dL)
REF = {'F0': 0.0160, 'F1': 0.0232}; res = {}; v = True
P(f'mu/M = {muM:.6e} (Ps 0,25); L_kan - L_kin: 2P1/2 (L 1) {muM * 1 / (n * n * Cv * Cv):.4e}, 2P3/2 (L 2) {muM * 2 / (n * n * Cv * Cv):.4e} (Ps 2P L 3/2: 4.994938e-06)')
for c in ('F0', 'F1'):
    R = {f: {k: rdJ(fnd(f'C{k}_{c}.txt'), L0, f) for k, L0 in (('P', 2.), ('N', 1.))} for f in (False, True)}
    ln = {f: av(R[f]['P'], 'D', *LW) - av(R[f]['N'], 'D', *LW) - DIR[2] - R[f]['P']['pr'] + R[f]['N']['pr'] for f in (False, True)}
    v &= abs(ln[False] - REF[c]) <= 1e-4 and all(R[False][k]['ok'] for k in 'PN')
    dP = av(R[True]['P'], 'D', *LW) - av(R[False]['P'], 'D', *LW); dN = av(R[True]['N'], 'D', *LW) - av(R[False]['N'], 'D', *LW); res[c] = ln[True] - ln[False]
    P(f"{c}: p = (dtheta - 2pi)/2pi: 2P3/2 {R[True]['P']['q']:.4e}, 2P1/2 {R[True]['N']['q']:.4e}; dD 2P3/2 {dP:+.2e}, 2P1/2 {dN:+.2e} MHz; "
      f"reszta PN {ln[False]:+.5f} -> {ln[True]:+.5f} MHz (zmiana {res[c]:+.2e} MHz = {res[c] * MHZ:+.2e} ueV)")
P(f"V (czytnik = ana1163 C, do 1e-4 MHz; biegi END bez STOP): {'TAK' if v else 'NIE'}")
dm = (res['F0'] + res['F1']) / 2; tm = 10969.0888 + dm
P(f"srednia F: zmiana {dm:+.2e} MHz = {dm * MHZ:+.2e} ueV; linia 10 969,0888 -> {tm:.4f} MHz = {29979.2458 / tm:.5f} cm = {tm * EV:.5f} ueV; od pomiaru 10 969,045(15): {tm - 10969.045:+.4f} MHz ({(tm - 10969.045) / .015:+.2f} sigma)")
P(f"H1272 (GLOWNA): |zmiana| {abs(dm):.2e} MHz -> {'bez wplywu' if abs(dm) <= .0015 else ('wplyw' if abs(dm) >= .005 else 'posrednie')}")
P('kanaly: wodor F = 0 i F = 1 osobno (MS1 = +-1/2 wobec MS2 = -1/2); 2P3/2 (bieg P, L 2) i 2P1/2 (bieg N, L 1)')
open(os.path.join(DD, 'out', 'ana1272.txt'), 'w').write('\n'.join(OUT) + '\n')
