# Audit 1083: rules H1083h, c, e (pre-registered in prereg1083.txt).  Pure MODE 1 started at the psi lock J of 1081; levc (windows 30-100 %,
# R_ref at window J, L) from ../section-1080/ana1080.py; references N0 3 from runs1080 (A_n3_L6, A_n3_L4).
import os, math, tarfile, numpy as np
D1083 = os.path.dirname(os.path.abspath(__file__)); P80 = os.path.join(D1083, '..', 'section-1080', 'ana1080.py')
src = open(P80).read(); src = src[:src.index('OR = ((3')]; __file__ = P80; exec(src); D = D1083; O = os.path.join(D, 'out', 'runs')
def A80(nm):
    with tarfile.open(os.path.join(D, '..', 'section-1080', 'runs', 'runs1080.tar.xz')) as t: return t.extractfile(f'runs/{nm}.txt').read().decode().splitlines()
def info(lines):
    r = levc(lines, 'EJa'); h, c, st = load(lines); n_ = r['ncyc']; a = 3 * n_ // 10
    r.update(N0=h['N0'], J=c['J_tot'][a:n_].mean(), Lw=c['L'][a:n_].mean()); return r
RUN = {'C0': info(A80('A_n3_L6')), 'E0': info(A80('A_n3_L4'))}
for nm in ('Pc', 'Pcp', 'Pe1', 'Pe2'): RUN[nm] = info(open(os.path.join(O, nm + '.txt')).read().splitlines())
pr('=== per bieg ===')
okh = True
for nm, r in RUN.items():
    ok = not r['st'] and r['ncyc'] >= 100 and (nm in ('C0', 'E0') or abs(r['J'] - r['N0']) <= 1e-6); okh &= ok
    pr(f"  {nm:3s}: N0 {r['N0']:.7f} | J - 3 {r['J'] - 3:+.4e} | J - N0 {r['J'] - r['N0']:+.2e} | L {r['Lw']:.7f} | R {MHZ(r['R']):+9.3f} +- {MHZ(r['sR']):.3f} MHz ({MZ2E(MHZ(r['R'])):+.5f} ueV) | cykle {r['ncyc']} | st {r['st']} {'T' if ok else 'N'}")
pr(f"H1083h: {'TAK' if okh else 'NIE'}")
d = MHZ(RUN['Pc']['R'] - RUN['C0']['R']); okc = abs(d) <= 2; alt = abs(MHZ(RUN['Pc']['R']) - 2.66) <= 3
pr(f"=== H1083c (GLOWNA C): R(Pc) - R(C0) {d:+.3f} MHz | R(Pc) w +2,66 +- 3: {alt} ===\nH1083c: {'TAK' if okc else 'NIE'}")
e = MHZ(RUN['Pe2']['R'] - RUN['E0']['R']); oke = abs(e) <= 2; pr(f"=== H1083e: R(Pe2) - R(E0) {e:+.3f} MHz ===\nH1083e: {'TAK' if oke else 'NIE'}")
pr('=== RAPORT ===')
for a, b in (('Pcp', 'C0'), ('Pe1', 'E0')): pr(f"  R({a}) - R({b}) {MHZ(RUN[a]['R'] - RUN[b]['R']):+.3f} MHz")
pr(f"  dR/dJ kolowa (Pcp - Pc) {MHZ(RUN['Pcp']['R'] - RUN['Pc']['R']) / (RUN['Pcp']['J'] - RUN['Pc']['J']):+.3e} MHz / jedn. J")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('c', okc), ('e', oke)): pr(f"H1083{k}: {'TAK' if v else 'NIE'}")
