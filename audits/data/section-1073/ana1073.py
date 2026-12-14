# Audit 1073: rules H1073h, f, m (pre-registered in prereg1073.txt).  lev / ser from ../section-1072/ana1072.py (windows 30-100 %, weighted k -> 0).
import os, math, numpy as np
D1073 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1073, '..', 'section-1072', 'ana1072.py')).read(); src = src[:src.index('K3, K8 =')]
__file__ = os.path.join(D1073, '..', 'section-1072', 'ana1072.py'); exec(src); D = D1073
_arc = arc
def arc(sec):
    if sec != '1073': return _arc(sec)
    O = os.path.join(D, 'out', 'runs'); return {f[:-4]: open(os.path.join(O, f)).read().splitlines() for f in os.listdir(O) if f.endswith('.txt')}
K3 = ('k05', 'k10', 'k20'); PRED, A, B = 26.03, 2.49, 31.39
pr('=== H1073h (GLOWNA H) ===')
rs = [meas(kt, arc('1073')[f'Z_P_Q_H_Z_n3_L3_q10_{kt}'], 3, 1.5, KV[kt]) for kt in K3]
okh = all('Ek' in r and not r['st'] and abs(r['Lk'] / 1.5 - 1) <= 1e-2 and abs(r['dr']) < 1e-6 for r in rs)
dl0 = np.polyfit([r['k'] for r in rs], [r['dL'] for r in rs], 1)[1] if all('Ek' in r for r in rs) else float('nan'); okh = okh and abs(dl0) <= 3e-4
for r in rs: pr(f"  k {r['k']}: Lk {r.get('Lk', float('nan')):.6f} dL {r.get('dL', float('nan')):+.2e} dr {r.get('dr', float('nan')):+.2e} ncyc {r['ncyc']} Jr {r.get('Jr', float('nan')):.6f} J-3 {r.get('Jt', float('nan')) - 3:+.3e} st {r['st']}")
pr(f"  dL0 {dl0:+.2e}"); pr(f"H1073h: {'TAK' if okh else 'NIE'}")
g = ser('1073', 'Z_P_Q_H_Z_n3_L3_q10_{k}', 1.5, K3); R, sR = MHZ(g['R']), MHZ(g['sR'])
pr('=== H1073f (GLOWNA F) ===')
okf = abs(R - PRED) <= max(3 * sR, 5.0)
pr(f"  R(L 3/2, e 0,866) {R:+.3f} +- {sR:.3f} MHz ({MZ2E(R):+.4f} ueV) | prognoza {PRED:+.2f} | roznica {R - PRED:+.3f} (prog {max(3 * sR, 5.0):.2f}) | per k " + ' / '.join(f"{MHZ(r[1]):+.2f}+-{MHZ(r[2]):.2f}" for r in g['rs']))
pr(f"H1073f: {'TAK' if okf else 'NIE'}")
pr('=== H1073m ===')
z = ser('1059', 'Z_P_Q_H_Z_n3_L5_q10_{k}', 2.5, K3); R5, s5 = MHZ(z['R']), MHZ(z['sR']); zz = (R - R5) / math.hypot(sR, s5); okm = zz > 2
pr(f"  R(L 3/2) - R(L 5/2) {R - R5:+.3f} MHz ({zz:+.1f} sigma); R(L 5/2) {R5:+.3f} +- {s5:.3f}")
pr(f"H1073m: {'TAK' if okm else 'NIE'}")
pr('=== RAPORT: n 3, R(e) ===')
for lab, e, r, s in (('L 3 SPHI kolowa', 0.0, 2.490, 0.011), ('L 5/2 Z', 0.5528, R5, s5), ('L 2 SPHI', 0.7454, 23.995, 2.755), ('L 3/2 Z', 0.8660, R, sR)):
    pr(f"  {lab:16s} e {e:.4f}: R {r:+8.3f} +- {s:.3f} MHz | a + b e^2 {A + B * e * e:+8.3f} | roznica {r - A - B * e * e:+.3f}")
zl = np.array([0.5528, 0.8660]); zy = np.array([R5, R]); bz = (zy[1] - zy[0]) / (zl[1] ** 2 - zl[0] ** 2); az = zy[0] - bz * zl[0] ** 2
pr(f"  sam kanal Z (2 punkty): R = a + b e^2: a {az:+.2f}, b {bz:+.2f} MHz; e = 0,7454 -> {az + bz * 0.7454 ** 2:+.2f} MHz (SPHI L 2: +23,995)")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('f', okf), ('m', okm)): pr(f"H1073{k}: {'TAK' if v else 'NIE'}")
