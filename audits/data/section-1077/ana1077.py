# Audit 1077: rules H1077h, v, c (pre-registered in prereg1077.txt).  levf of ../section-1076/ana1076.py; base from runs1076.
import os, math, tarfile, numpy as np
D1077 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1077, '..', 'section-1076', 'ana1076.py')).read(); src = src[:src.index('OR = (')]
__file__ = os.path.join(D1077, '..', 'section-1076', 'ana1076.py'); exec(src); D = D1077
TXT = {}
with tarfile.open(os.path.join(D, '..', 'section-1076', 'runs', 'runs1076.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt'): TXT[b[:-4]] = tf.extractfile(m).read().decode()
for f in os.listdir(os.path.join(D, 'out', 'runs')):
    if f.endswith('.txt'): TXT[f[:-4]] = open(os.path.join(D, 'out', 'runs', f)).read()
import builtins
_open = builtins.open
O = '/nonexistent'
def levv(name, Li):
    class F:
        def __init__(s, t): s.t = t
        def read(s): return s.t
    g = globals(); old = g.get('open'); g['open'] = lambda p, *a, **k: F(TXT[os.path.basename(p)[:-4]]) if p.startswith(O) else _open(p, *a, **k)
    try: return levf(name, Li)
    finally: g['open'] = old if old else _open
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0)); MC4 = 18.66
R = {v: {o: levv(f'{v}_n{o[0]}_L{int(2 * o[1])}', o[1]) for o in OR} for v in ('F', 'A', 'B', 'C')}
NAME = {'F': 'baza 1076', 'A': 'LL 0', 'B': 'XRET 0', 'C': 'SAVG 0'}
okh = True; okv = False; okc = True; BAND = {}
for v in ('F', 'A', 'B', 'C'):
    pr(f"=== {v}: {NAME[v]} ===")
    for o in OR:
        r = R[v][o]; ok = not r['st'] and r['ncyc'] >= 100 and abs(r['L'] / o[1] - 1) <= 1e-2
        if v != 'F': okh &= ok
        pr(f"  n {o[0]} L {o[1]}: R {MHZ(r['R']):+9.3f} +- {MHZ(r['sR']):.3f} MHz ({MZ2E(MHZ(r['R'])):+.4f} ueV) | wobec bazy {MHZ(r['R'] - R['F'][o]['R']):+8.3f} |"
           f" J - n {r['J'] - o[0]:+.3e} | dE/E {r['dE'] / r['E']:+.2e} | cykle {r['ncyc']} | st {r['st']} {'T' if ok else 'N'}")
    rel = [MHZ(R[v][(3, L)]['R'] - R[v][(3, 3.0)]['R']) for L in (2.5, 2.0, 1.5)]; BAND[v] = max(rel) - min(rel)
    if v != 'F': okv |= BAND[v] < 5
    circ = [MHZ(R[v][(n, float(n))]['R']) for n in (2, 3)]
    if v != 'F': okc &= all(abs(x - MC4) <= 2 for x in circ)
    pr(f"  n 3 wzgledem kolowej: " + ' / '.join(f'{x:+.3f}' for x in rel) + f" MHz | pasmo {BAND[v]:.3f} | kolowe n 2 / n 3 " + ' / '.join(f'{x:+.3f}' for x in circ) + f" (mu/C^4 {MC4})")
pr(f"H1077h: {'TAK' if okh else 'NIE'}")
pr(f"H1077v: pasma A / B / C {BAND['A']:.2f} / {BAND['B']:.2f} / {BAND['C']:.2f} MHz (baza {BAND['F']:.2f}) -> {'TAK' if okv else 'NIE'}")
pr(f"H1077c: {'TAK' if okc else 'NIE'}")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('v', okv), ('c', okc)): pr(f"H1077{k}: {'TAK' if v else 'NIE'}")
