# Audit 1215: rules H1215h, k, s, p (prereg1215.txt; H1215i is printed by runs/all.sh).  Ps 2S parts B (Darwin) and C (contact + virtual annihilation)
# in track 1116 (local1215, S orbit (2, 1/2)) against the spinless reference ZP of 1204 on the same orbit: E = HA (EJs - cm) over WL (lesson 1068).
# B = B_k2 - ZP_k2; C(o-Ps) = O_k2 - B_k2; C(p-Ps) = Pp_k2 - B_k2.  nu_J o-Ps fully from track 1116: A (1205) + B + C - spin_J (1214).
# ENV: RUNS (default out/runs), R1204 (unpacked 1204 reference runs; default: unpack to scratchpad), WL0 / WL1 (default 1e5 / 2e5), NOWRITE.
import os, re, math, tarfile, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0   # exec overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MHZ = 4.135667696e-3; WL = (float(os.environ.get('WL0', 1e5)), float(os.environ.get('WL1', 2e5)))
R1204 = os.environ.get('R1204', '/tmp/claude-1000/s/069245006898/scratchpad/u1204')
if not os.path.exists(os.path.join(R1204, 'runs', 'ZP_k4.txt')):
    os.makedirs(R1204, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1204', 'runs', 'runs1204.tar.xz')) as tf: tf.extractall(R1204, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('ZP_k2.txt', 'ZP_k4.txt')], filter='data')
def lev(fn):
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / 8; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); R = dict(t=c['t'], E=HA * (c['EJs'] - cm), x=c['L'] - c['Lcm'] - .5)
    u = (c['t'] >= WL[0]) & (c['t'] <= WL[1]); ls = open(fn).read().splitlines(); nc = [l for l in ls if l.startswith('# 947 contacts')]
    ok = any(l.startswith('# END') for l in ls[-3:]) and not any('STOP' in l for l in ls)   # 1215: '# 947 contacts' is printed after END
    return dict(E=av(R, 'E', *WL), J=float(J[u].mean()), x=av(R, 'x', *WL), ok=ok, con=nc[0].split()[3:6:2] if nc else None)
ref = {k: lev(os.path.join(R1204, 'runs', f'ZP_{k}.txt')) for k in ('k2', 'k4')}; run = {n: lev(os.path.join(RUNS, n + '.txt')) for n in ('B_k2', 'O_k2', 'O_k4', 'Pp_k2')}
okh = True
for n, r in run.items():
    k = n[-2:]; d = r['E'] - ref[k]['E']; h = r['ok'] and abs(r['J'] - 2) <= 1e-4 and abs(r['x']) <= 1e-3; okh &= h
    P(f"  {n}: END bez STOP {r['ok']}, J - 2 {r['J'] - 2:+.3e}, x {r['x']:+.3e}, kontakty / zdarzenia {r['con']}; E - E(ZP_{k}) {d:+.3f} MHz = {d * MHZ:+.4f} ueV; z dJ (mu/n^3) {HA * mu / 8 * (r['J'] - ref[k]['J']):+.3f} MHz")
P(f"H1215h: {'TAK' if okh else 'NIE'}")
t2, t4 = run['O_k2']['E'] - ref['k2']['E'], run['O_k4']['E'] - ref['k4']['E']; qk = t4 / t2 - 1; P(f"H1215k: {'TAK' if abs(qk) <= .01 else 'NIE'} (o-Ps B + C: k2 {t2:+.3f}, k4 {t4:+.3f} MHz; k4 / k2 - 1 = {qk:+.2e}, prog 0,01)")
t = open(os.path.join(DD, '..', 'section-1201', 'out', 'ana1201.txt')).read(); g = lambda rx: float(re.search(rx, t).group(1))
B9, C9, CLO = g(r'B \(Darwin 2S, DARW\) ([-+0-9.]+)'), g(r'C \(kontakt \+ anihilacja 2S\) ([-+0-9.]+)'), g(r'C \(kontakt \+ anihilacja 2S\) prototyp [-+0-9.]+, LO ([-+0-9.]+)')
B = run['B_k2']['E'] - ref['k2']['E']; Co = run['O_k2']['E'] - run['B_k2']['E']; Cp = run['Pp_k2']['E'] - run['B_k2']['E']
P(f'  tor 1116: B (Darwin 2S) {B:+.3f} MHz (linia 923 {B9:+.3f}, stosunek {B / B9:.5f}); C o-Ps {Co:+.3f} MHz (linia 923 {C9:+.3f}, stosunek {Co / C9:.5f}; LO {CLO:+.3f}, {Co / CLO:.5f})')
P(f"H1215s (GLOWNA): {'TAK' if abs(B / B9 - 1) <= .02 and abs(Co / C9 - 1) <= .02 else 'NIE'} (prog 2 %)")
P(f"H1215p: {'TAK' if abs(Cp / Co / -.75 - 1) <= .02 else 'NIE'} (C p-Ps {Cp:+.3f} MHz; C(p) / C(o) {Cp / Co:+.5f} wobec -3/4 (LO: kontakt 4/7, anihilacja 3/7 nadsubtelnej), prog 2 %)")
hf = Co - Cp; P(f'  raport: 2^3S1 - 2^1S0 w prototypie {hf:+.3f} MHz = {299792.458 / hf:.4f} mm = {hf * MHZ:.4f} ueV (bez pomiaru w tabeli; LO 7/12 alpha^4 mc^2 / 8 x s^2 = {350377.080 * .999474672 * 7 / 96:.3f} MHz)')
t = open(os.path.join(DD, '..', 'section-1205', 'out', 'ana1205.txt')).read(); An = float(re.search(r'baza = A \(tor 1116\) ([-+0-9.]+)', t).group(1)); base = An + B + Co
t = open(os.path.join(DD, '..', 'section-1214', 'out', 'ana1214.txt')).read(); SP = {j: float(re.search(rf'nu{j}: spin ([-+0-9.]+)', t).group(1)) for j in (2, 1, 0)}
O14 = {j: float(re.search(rf'nu{j}: spin [-+0-9.]+ \(1205: [-+0-9.]+\); nu ([-+0-9.]+)', t).group(1)) for j in (2, 1, 0)}
MEAS = {2: (8627.94, .95, 'Sheldon i in. 2023'), 1: (13012.42, 1.68, 'Hagena i in. 1993'), 0: (18501.02, .61, 'Gurung i in. 2020')}
P(f'== nu_J o-Ps w calosci z toru 1116: baza A {An:+.3f} + B {B:+.3f} + C {Co:+.3f} = {base:+.3f} MHz (1205 / 1214: +10798.677; LO +10949.284) ==')
for j in (2, 1, 0):
    nu = base - SP[j]; m, sg, rf = MEAS[j]; d = nu - m
    P(f'  nu{j}: {nu:+.3f} MHz = {299792.458 / nu:.4f} mm = {nu * MHZ:.4f} ueV; wobec {m}({sg}) {rf}: {d:+.3f} MHz ({d / m:+.4f}, {d / sg:+.0f} sigma); w 1214 {O14[j] - m:+.3f}')
nl = base; m = 11180.0; P(f'  2^3S1 - 2^1P1 (regula singletu): {nl:+.3f} MHz = {299792.458 / nl:.4f} mm = {nl * MHZ:.4f} ueV wobec 11180(6,4) Ley i in. 1994: {nl - m:+.3f} MHz ({(nl - m) / m:+.4f}); w 1211 -381.323')
P('kanaly: o-Ps -- O (+1/2, +1/2), linie nu_J i 2^3S1 - 2^1P1; p-Ps -- Pp (+1/2, -1/2; HFC SS = -3/4, bez anihilacji), raport 2^1S0; B bez spinu wspolne')
os.makedirs(os.path.join(DD, 'out'), exist_ok=True)
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1215.txt'), 'w').write('\n'.join(OUT) + '\n')
