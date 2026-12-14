# Audit 1086: rules H1086h, e, k (pre-registered in prereg1086.txt).  1080 runs (7 orbits, H / H/2) with CMD 1: R_s from EJs, R_a from EJa.
import os, math, tarfile, numpy as np
D1086 = os.path.dirname(os.path.abspath(__file__)); P80 = os.path.join(D1086, '..', 'section-1080', 'ana1080.py')
src = open(P80).read(); src = src[:src.index('OR = ((3')]; __file__ = P80; exec(src); D = D1086; O = os.path.join(D, 'out', 'runs')
def arc(nm):
    with tarfile.open(os.path.join(D, '..', 'section-1080', 'runs', 'runs1080.tar.xz')) as t: return t.extractfile(f'runs/{nm}.txt').read().decode().splitlines()
def same(new, old):
    a = [l for l in new if not l.startswith('# 1085') and not l.startswith('# k t')]; a = [l if l.startswith('#') else ' '.join(l.split(' ')[:-6]) for l in a]
    return a == [l for l in old if not l.startswith('# k t')]
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0)); RES = {}; okh = True
pr('=== per orbita ===')
for n, L in OR:
    for tag, p in (('H', 'A'), ('H/2', 'B')):
        nm = f'{p}_n{n}_L{int(2 * L)}'; lines = open(os.path.join(O, nm + '.txt')).read().splitlines(); idt = same(lines, arc(nm))
        s, a = levc(lines, 'EJs'), levc(lines, 'EJa'); ok = not s['st'] and idt; okh &= ok; RES[(n, L, tag)] = (s, a)
        pr(f"  n {n} L {L} {tag:3s}: R_s {MHZ(s['R']):+8.3f} +- {MHZ(s['sR']):.3f} MHz ({MZ2E(MHZ(s['R'])):+.5f} ueV) | R_a {MHZ(a['R']):+8.3f} | R_s - R_a {MHZ(s['R'] - a['R']):+8.3f} | cykle {s['ncyc']} | ident {idt} | st {s['st']} {'T' if ok else 'N'}")
pr(f"H1086h: {'TAK' if okh else 'NIE'}")
oke = all(abs(MHZ(RES[(n, L, 'H/2')][0]['R'])) <= 1 for n, L in OR); pr(f"=== H1086e (GLOWNA E): |R_s(H/2)| <= 1 MHz ===\nH1086e: {'TAK' if oke else 'NIE'}")
pr('=== H1086k: |R_s(H) - R_s(H/2)| <= max(2, 3 sigma) ===')
okk = True
for n, L in OR:
    x, y = RES[(n, L, 'H')][0], RES[(n, L, 'H/2')][0]; d, s = MHZ(x['R'] - y['R']), MHZ(math.hypot(x['sR'], y['sR'])); ok = abs(d) <= max(2, 3 * s); okk &= ok
    pr(f"  n {n} L {L}: {d:+.3f} +- {s:.3f} MHz {'T' if ok else 'N'}")
pr(f"H1086k: {'TAK' if okk else 'NIE'}")
pr('=== RAPORT: szacunek Delta 3D (1081: Delta EJa 1 063,843 MHz; kolowa R_a +2,66, eliptyczna R_a +18,86 z polem) ===')
c, e = RES[(3, 3.0, 'H')], RES[(3, 2.0, 'H')]; dc, de = MHZ(c[0]['R'] - c[1]['R']), MHZ(e[0]['R'] - e[1]['R'])
pr(f"  bez pola (H): R_s - R_a kolowa L 3 {dc:+.3f}, eliptyczna L 2 {de:+.3f} MHz; kolowa przy blokadzie (1085 Pc) R_s - R_a -2,547")
est = 1063.843 + (-2.547) - de; pr(f"  szacunek Delta_EJs ~ 1 063,843 + (-2,547) - ({de:+.3f}) = {est:.3f} MHz (Dirac 1 080,832; {est / 1080.832:.5f})")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('e', oke), ('k', okk)): pr(f"H1086{k}: {'TAK' if v else 'NIE'}")
