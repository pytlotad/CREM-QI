# Audit 1230: scale a of the S shift runs at C = 274 (Z274 reference, B274 Darwin only) vs 1229 (C 137: a = 1.9333e-4 from B1_k4).
# Reading as ana1217 (lev copied); HA keeps the C 137 factor s^2, so the LO target is scaled by (137/274)^2.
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

# ---- audit 1230 ----
ref = lev(os.path.join(RUNS, 'Z274.txt')); b = lev(os.path.join(RUNS, 'B274.txt'))
ok = ref['ok'] and b['ok'] and abs(b['J'] - n) <= 1e-4 and abs(ref['J'] - n) <= 1e-4 and abs(b['x']) <= 1e-3 and b['con'] and b['con'][0] == b['con'][1]
S = b['E'] - ref['E']
P(f"  Z274: END bez STOP {ref['ok']}, J - 1 {ref['J'] - n:+.3e}, x {ref['x']:+.3e};  B274: END bez STOP {b['ok']}, J - 1 {b['J'] - n:+.3e}, x {b['x']:+.3e}, kontakty / zdarzenia {b['con']}")
P(f"H1230h (biegi poprawne): {'TAK' if ok else 'NIE'}")
X = 7.2973525693e-3 ** 4 * 1.2355899662e20 / 1e6; f = (137 / 274) ** 2; BLO = 8 * 3 / 96 * X; HAmu = HA * mu
T = BLO * f; cur = -1.5 * n ** 2 / HAmu * T * T; a274 = (S - T - cur) / T; a137 = 1.9333e-4
P(f"  B274: S {S:+.4f} MHz (odczyt HA jak przy C 137); LO x (137/274)^2 {T:+.4f}; nadwyzka {S - T:+.4f} ({(S - T) / T:+.4e}); krzywizna {cur:+.4f}; a(274) {a274:+.4e}")
r = a274 / a137
P(f"  a(274) / a(137) = {r:.4f} (1/C^2: 0,25; stala: 1)")
cls = 'relatywistyczna (1/C^2)' if 0.2 <= r <= 0.3 else ('stala (odczyt)' if 0.85 <= r <= 1.15 else 'inna')
P(f"H1230c (klasyfikacja): {cls}")
P('kanaly: bieg bez spinu (B, Darwin) -- p-Ps = o-Ps z konstrukcji; skala a wspolna dla O i B (1229)')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1230.txt'), 'w').write('\n'.join(OUT) + '\n')
