# Audit 1217: rules H1217h, k, s, p (prereg1217.txt).  Ps 1S hyperfine in track 1116 (local1215, Langer orbit (1, 1/2)) from contact (HFC) and virtual
# annihilation (ANN) phase jumps, as 962 on line 923.  E = HA (EJs - cm), cm with k = mu / n^3 (n = 1, as rdn of 1207), over WL (same orbit, lesson 1068).
# HFS = O1_k4 - P1_k4; C(o) = O1 - B1, C(p) = P1 - B1 (B1 = Darwin only); contact X = -4 C(p) / 3, annihilation A = C(o) + C(p) / 3.
# ENV: RUNS (default out/runs), R1207 (unpacked 1207 reference runs; default: unpack to scratchpad), WL0 / WL1 (default 1e5 / 2e5), NOWRITE.
import os, re, math, tarfile, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0   # exec overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; n = 1; MHZ = 4.135667696e-3; WL = (float(os.environ.get('WL0', 1e5)), float(os.environ.get('WL1', 2e5)))
R1207 = os.environ.get('R1207', '/tmp/claude-1000/s/069245006898/scratchpad/u1207')
if not os.path.exists(os.path.join(R1207, 'runs', 'S1_ZP_k8.txt')):
    os.makedirs(R1207, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1207', 'runs', 'runs1207.tar.xz')) as tf: tf.extractall(R1207, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('S1_ZP_k4.txt', 'S1_ZP_k8.txt')], filter='data')
def lev(fn):
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); R = dict(t=c['t'], E=HA * (c['EJs'] - cm), x=c['L'] - c['Lcm'] - .5)
    u = (c['t'] >= WL[0]) & (c['t'] <= WL[1]); ls = open(fn).read().splitlines(); nc = [l for l in ls if l.startswith('# 947 contacts')]
    ok = any(l.startswith('# END') for l in ls[-3:]) and not any('STOP' in l for l in ls)   # '# 947 contacts' is printed after END (1215)
    return dict(E=av(R, 'E', *WL), J=float(J[u].mean()), x=av(R, 'x', *WL), ok=ok, con=nc[0].split()[3:6:2] if nc else None)
ref = {k: lev(os.path.join(R1207, 'runs', f'S1_ZP_{k}.txt')) for k in ('k4', 'k8')}; run = {m: lev(os.path.join(RUNS, m + '.txt')) for m in ('B1_k4', 'O1_k4', 'O1_k8', 'P1_k4')}
okh = True
for m, r in run.items():
    k = m[-2:]; d = r['E'] - ref[k]['E']; h = r['ok'] and abs(r['J'] - n) <= 1e-4 and abs(r['x']) <= 1e-3 and r['con'] and r['con'][0] == r['con'][1]; okh &= bool(h)
    P(f"  {m}: END bez STOP {r['ok']}, J - 1 {r['J'] - n:+.3e}, x {r['x']:+.3e}, kontakty / zdarzenia {r['con']}; E - E(S1_ZP_{k}) {d:+.3f} MHz = {d * MHZ:+.4f} ueV; z dJ (mu/n^3) {HA * mu / n ** 3 * (r['J'] - ref[k]['J']):+.3f} MHz")
P(f"H1217h: {'TAK' if okh else 'NIE'}")
t4, t8 = run['O1_k4']['E'] - ref['k4']['E'], run['O1_k8']['E'] - ref['k8']['E']; qk = t8 / t4 - 1; P(f"H1217k: {'TAK' if abs(qk) <= .01 else 'NIE'} (o-Ps B + C: k4 {t4:+.3f}, k8 {t8:+.3f} MHz; k8 / k4 - 1 = {qk:+.2e}, prog 0,01)")
t = open(os.path.join(DD, '..', 'section-962', 'out', 'ana962.txt')).read(); H9 = float(re.search(r'Delta\(1S\) ([-+0-9.]+) MHz', t).group(1))
K9, A9 = float(re.search(r'kontakt \(955\) ([-+0-9.]+) MHz', t).group(1)), float(re.search(r'anihilacja ([-+0-9.]+) MHz', t).group(1))
B = run['B1_k4']['E'] - ref['k4']['E']; Co = run['O1_k4']['E'] - run['B1_k4']['E']; Cp = run['P1_k4']['E'] - run['B1_k4']['E']; HF = run['O1_k4']['E'] - run['P1_k4']['E']
X, A = -4 * Cp / 3, Co + Cp / 3
P(f'  tor 1116 (1S): B (Darwin) {B:+.3f} MHz; C o-Ps {Co:+.3f}, C p-Ps {Cp:+.3f} MHz; kontakt X {X:+.3f} (962: {K9:+.3f}, {X / K9:.5f}), anihilacja {A:+.3f} (962: {A9:+.3f}, {A / A9:.5f}; udzial {A / HF:.4f}, LO 3/7 = {3 / 7:.4f})')
P(f"H1217s (GLOWNA): {'TAK' if abs(HF / H9 - 1) <= .02 else 'NIE'} (nadsubtelna 1S {HF:+.3f} MHz wobec 962 {H9:+.3f}, stosunek {HF / H9:.5f}; prog 2 %)")
P(f"H1217p: {'TAK' if abs(Cp / Co / -.75 - 1) <= .02 else 'NIE'} (C(p) / C(o) {Cp / Co:+.5f} wobec -3/4, prog 2 %)")
m, sg = 203389.1, .74; LO = 350377.080 * .999474672 * 7 / 12
P(f'  nadsubtelna Ps 1S: {HF:+.3f} MHz = {299792.458 / HF:.4f} mm = {HF * MHZ:.4f} ueV wobec 203 389,1(0,74) MHz Ritter i in. 1984: {HF - m:+.3f} MHz ({(HF - m) / m:+.4e}, {(HF - m) / sg:+.0f} sigma, {(HF - m) * MHZ:+.4f} ueV); w 962 {H9 - m:+.3f}; LO 7/12 alpha^4 mc^2 x s^2 {LO:+.3f} MHz ({HF / LO:.5f})')
P('kanaly: o-Ps -- O1 (+1/2, +1/2); p-Ps -- P1 (+1/2, -1/2; kontakt -3/4, bez anihilacji); B1 bez spinu wspolne; nadsubtelna = o-Ps - p-Ps')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1217.txt'), 'w').write('\n'.join(OUT) + '\n')
