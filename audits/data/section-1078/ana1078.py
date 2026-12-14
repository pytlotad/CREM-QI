# Audit 1078: rules H1078h, k, e (pre-registered in prereg1078.txt).  levv / levf of ../section-1077/ana1077.py; base (H 0.005) from runs1076.
import os, math, tarfile, numpy as np
D1078 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1078, '..', 'section-1077', 'ana1077.py')).read(); src = src[:src.index('\nOR = ((3')]
src = src.replace("os.path.join(D, 'out', 'runs'", "os.path.join(D1078, 'out', 'runs'")
__file__ = os.path.join(D1078, '..', 'section-1077', 'ana1077.py'); exec(src); D = D1078
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0))
B = {o: levv(f'F_n{o[0]}_L{int(2 * o[1])}', o[1]) for o in OR}; Hh = {o: levv(f'H_n{o[0]}_L{int(2 * o[1])}', o[1]) for o in OR}
okh = True; okk = True; ne = 0
pr('=== R przy H 0,005 (1076) i H 0,0025 ===')
for o in OR:
    a, b = B[o], Hh[o]; ok = not b['st'] and b['ncyc'] >= 100 and abs(b['L'] / o[1] - 1) <= 1e-2; okh &= ok
    d = MHZ(b['R'] - a['R']); s = MHZ(math.hypot(a['sR'], b['sR'])); circ = o[1] == o[0]
    if circ: okk &= abs(d) <= 0.5
    else: ne += abs(d) > max(5, 3 * s)
    pr(f"  n {o[0]} L {o[1]}: R(H) {MHZ(a['R']):+9.3f} +- {MHZ(a['sR']):.3f} | R(H/2) {MHZ(b['R']):+9.3f} +- {MHZ(b['sR']):.3f} MHz ({MZ2E(MHZ(b['R'])):+.4f} ueV) | roznica {d:+8.3f} +- {s:.3f}"
       f" | Richardson {MHZ(b['R']) + d / 15:+9.3f} | J - n {b['J'] - o[0]:+.3e} (H: {a['J'] - o[0]:+.3e}) | dE/E {b['dE'] / b['E']:+.2e} | cykle {b['ncyc']} | st {b['st']} {'T' if ok else 'N'}")
for lab, X in (('H', B), ('H/2', Hh)):
    rel = [MHZ(X[(3, L)]['R'] - X[(3, 3.0)]['R']) for L in (2.5, 2.0, 1.5)]; pr(f"  pasmo n 3 ({lab}): " + ' / '.join(f'{x:+.3f}' for x in rel) + f" -> {max(rel) - min(rel):.3f} MHz")
oke = ne >= 2
pr(f"H1078h: {'TAK' if okh else 'NIE'}"); pr(f"H1078k: {'TAK' if okk else 'NIE'}"); pr(f"H1078e: {ne}/5 eliptycznych zmienia sie -> {'TAK' if oke else 'NIE'}")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('k', okk), ('e', oke)): pr(f"H1078{k}: {'TAK' if v else 'NIE'}")
