# Audit 1082: rules H1082h, s, p (pre-registered in prereg1082.txt).  Circular n 3, L 3 with switches; meas (ana911, last 20 %) with EJ := EJa;
# R = D - R_ref(J, L) at run J, L; k series linear k -> 0.  Pure reference P = +18.923 MHz (1080 A_n3_L6, windows); also P by meas from runs1080.
import os, math, tarfile, numpy as np
D1082 = os.path.dirname(os.path.abspath(__file__)); P69 = os.path.join(D1082, '..', 'section-1069', 'ana1069.py')
src = open(P69).read(); src = src[:src.index('S = {(j, ch)')]; __file__ = P69; exec(src)
D = D1082; O = os.path.join(D, 'out', 'runs')
def load(lines):
    h, c, st = _load(lines); c = dict(c); c['EJ'] = c['EJa']; return h, c, st
def Rof(lines, k):
    r = meas('x', lines, 3, 3.0, k); r['R'] = r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) if 'Ek' in r else float('nan'); return r
with tarfile.open(os.path.join(D, '..', 'section-1080', 'runs', 'runs1080.tar.xz')) as t: PL = t.extractfile('runs/A_n3_L6.txt').read().decode().splitlines()
P = 18.923; Pm = MHZ(Rof(PL, 0)['R'])
pr(f"odniesienie czyste P = +{P:.3f} MHz (1080, okna); ta sama miara meas z runs1080 A_n3_L6: {Pm:+.3f} MHz")
KK = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); okh = True; RES = {}
def get(v, ch, kt): return Rof(rd(f'{v}_P_F_H_{ch}_n3_L6_q10_{kt}'), dict(KK)[kt])
pr('=== per bieg ===')
for v, chs, kts in (('B', ('F0', 'F1'), KK), ('Q', ('F0', 'F1'), KK), ('K', ('F0', 'F1'), KK[1:2]), ('KQ', ('F0', 'F1'), KK[1:2]), ('S', ('F0',), KK)):
    for ch in chs:
        rs = [get(v, ch, kt) for kt, _ in kts]
        for r in rs:
            ok = not r['st'] and r['ncyc'] >= 100; okh &= ok
            pr(f"  {v:2s} {ch} k {r['k']}: R {MHZ(r['R']):+9.3f} MHz | J - 3 {r['Jt'] - 3:+.3e} | L - 3 {r['Lk'] - 3:+.3e} | ncyc {r['ncyc']} | st {r['st']} {'T' if ok else 'N'}")
        R0 = np.polyfit([r['k'] for r in rs], [r['R'] for r in rs], 1)[1] if len(rs) == 3 else rs[0]['R']; RES[(v, ch)] = MHZ(R0)
pr('=== R per wariant (serie k: k -> 0 liniowo) ===')
for (v, ch), x in RES.items(): pr(f"  {v:2s} {ch}: R {x:+9.3f} MHz ({MZ2E(x):+.5f} ueV) | - B {x - RES[('B', ch if ch in ('F0', 'F1') else 'F0')]:+8.3f} | - P {x - P:+8.3f}")
ref81 = {'F0': 2.663, 'F1': 2.652}
for ch in ('F0', 'F1'):
    ok = abs(RES[('B', ch)] - ref81[ch]) <= 1; okh &= ok; pr(f"  B {ch} wobec 1081 {ref81[ch]:+.3f}: {RES[('B', ch)] - ref81[ch]:+.3f} MHz {'T' if ok else 'N'}")
pr(f"H1082h: {'TAK' if okh else 'NIE'}")
pr('=== H1082s (GLOWNA S): dokladnie jeden z Q / K / S w P +- 2 MHz (w obu kanalach) ===')
hit = {v: all(abs(RES[(v, ch)] - P) <= 2 for ch in (('F0', 'F1') if v != 'S' else ('F0',))) for v in ('Q', 'K', 'S')}
pr('  ' + ' | '.join(f"{v}: {'w P' if h else 'poza'}" for v, h in hit.items())); oks = sum(hit.values()) == 1; pr(f"H1082s: {'TAK' if oks else 'NIE'}")
pr('=== H1082p: KQ w P +- 2 MHz ===')
okp = all(abs(RES[('KQ', ch)] - P) <= 2 for ch in ('F0', 'F1')); pr(f"H1082p: {'TAK' if okp else 'NIE'}")
pr('=== RAPORT: addytywnosc (kanal osobno) ===')
for ch in ('F0', 'F1'):
    B_ = RES[('B', ch)]; wq, wk = B_ - RES[('Q', ch)], B_ - RES[('K', ch)]; ws = B_ - RES[('S', 'F0')]
    pr(f"  {ch}: R_B - P {B_ - P:+.3f} | wklad chi (B - Q) {wq:+.3f} | psi (B - K) {wk:+.3f} | spin (B - S) {ws:+.3f} | suma {wq + wk + ws:+.3f} | spiny bez pol (KQ - P) {RES[('KQ', ch)] - P:+.3f} MHz")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('s', oks), ('p', okp)): pr(f"H1082{k}: {'TAK' if v else 'NIE'}")
