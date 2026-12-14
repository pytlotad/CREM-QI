# Audit 1075: rules H1075h, r, z (pre-registered in prereg1075.txt).  lev / ser from ../section-1072/ana1072.py; DX 0.4 reference from runs1073.
import os, math, numpy as np
D1075 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1075, '..', 'section-1072', 'ana1072.py')).read(); src = src[:src.index('K3, K8 =')]
__file__ = os.path.join(D1075, '..', 'section-1072', 'ana1072.py'); exec(src); D = D1075
_arc = arc
def arc(sec):
    if sec != '1075': return _arc(sec)
    O = os.path.join(D, 'out', 'runs'); return {f[:-4]: open(os.path.join(O, f)).read().splitlines() for f in os.listdir(O) if f.endswith('.txt')}
K3 = ('k05', 'k10', 'k20'); RC = 2.49
pr('=== H1075h (GLOWNA H) ===')
rs = [meas(kt, arc('1075')[f'Z_P_Q_H_Z_n3_L3_q10_{kt}_dx02'], 3, 1.5, KV[kt]) for kt in K3]
okh = all('Ek' in r and not r['st'] and abs(r['Lk'] / 1.5 - 1) <= 1e-2 and abs(r['dr']) < 1e-6 for r in rs)
dl0 = np.polyfit([r['k'] for r in rs], [r['dL'] for r in rs], 1)[1] if all('Ek' in r for r in rs) else float('nan'); okh = okh and abs(dl0) <= 3e-4
for r in rs: pr(f"  k {r['k']}: Lk {r.get('Lk', float('nan')):.6f} dL {r.get('dL', float('nan')):+.2e} dr {r.get('dr', float('nan')):+.2e} ncyc {r['ncyc']} Jr {r.get('Jr', float('nan')):.6f} J-3 {r.get('Jt', float('nan')) - 3:+.3e} st {r['st']}")
pr(f"  dL0 {dl0:+.2e}"); pr(f"H1075h: {'TAK' if okh else 'NIE'}")
g2 = ser('1075', 'Z_P_Q_H_Z_n3_L3_q10_{k}_dx02', 1.5, K3); g4 = ser('1073', 'Z_P_Q_H_Z_n3_L3_q10_{k}', 1.5, K3)
R2, s2_, R4, s4 = MHZ(g2['R']), MHZ(g2['sR']), MHZ(g4['R']), MHZ(g4['sR'])
pr('=== H1075r (GLOWNA R) ===')
d = R2 - R4; sg = math.hypot(s2_, s4); okr = abs(d) > max(3 * sg, 5.0)
pr(f"  R(DX 0,2) {R2:+.3f} +- {s2_:.3f} MHz ({MZ2E(R2):+.4f} ueV) | R(DX 0,4) {R4:+.3f} +- {s4:.3f} | roznica {d:+.3f} (prog {max(3 * sg, 5.0):.2f})")
for a, b in zip(g2['rs'], g4['rs']): pr(f"    k {a[0]}: DX 0,2 {MHZ(a[1]):+.2f}+-{MHZ(a[2]):.2f} | DX 0,4 {MHZ(b[1]):+.2f}+-{MHZ(b[2]):.2f} | roznica {MHZ(a[1] - b[1]):+.2f} MHz")
for lab, g in (('DX 0,2', g2), ('DX 0,4', g4)):
    p = np.polyfit([r[0] for r in g['rs']], [r[1] for r in g['rs']], 1); pr(f"    nachylenie w k {lab}: {MHZ(p[0]):+.2f} MHz / k")
pr(f"H1075r: {'TAK' if okr else 'NIE'}")
pr('=== H1075z ===')
okz = abs(R2 - RC) <= 5; pr(f"  R(DX 0,2) - kolowa {R2 - RC:+.3f} MHz {'T' if okz else 'N'}"); pr(f"H1075z: {'TAK' if okz else 'NIE'}")
if abs(d) > 0: pr(f"  RAPORT: liniowo w DX -> 0 (z 0,4 i 0,2): {R2 + d:+.3f} MHz; w DX^2: {R2 + d / 3:+.3f} MHz")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('r', okr), ('z', okz)): pr(f"H1075{k}: {'TAK' if v else 'NIE'}")
