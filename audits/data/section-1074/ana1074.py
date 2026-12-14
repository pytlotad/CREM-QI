# Audit 1074: rules H1074a, k, q (pre-registered in prereg1074.txt).  (A) classical Darwin two-body energy, first order in 1/c^2, Kepler average;
# (B) R(q) from archives 1065 / 1066 with lev / ser of ../section-1072/ana1072.py.
import os, math, numpy as np
from mpmath import mp, mpf, quad, cos, sqrt, pi
D1074 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1074, '..', 'section-1072', 'ana1072.py')).read(); src = src[:src.index('K3, K8 =')]
__file__ = os.path.join(D1074, '..', 'section-1072', 'ana1072.py'); exec(src); D = D1074
mp.dps = 40; m1 = mpf('1836.15267343'); m2 = mpf(1); Mt = m1 + m2; mu = m1 * m2 / Mt; c = mpf(137)
def avg(f, J, L):   # time average over a Kepler orbit with actions (J, L): r = a (1 - e cos E), dt ~ (1 - e cos E) dE
    a = J * J / mu; e = sqrt(1 - (L / J) ** 2)
    def g(E):
        r = a * (1 - e * cos(E)); p2 = 2 * mu * (1 / r - 1 / (2 * a)); pr2 = p2 - L * L / (r * r); return f(r, p2, pr2) * (1 - e * cos(E))
    return quad(g, [0, pi / 2, pi, 3 * pi / 2, 2 * pi]) / (2 * pi), e
H2 = lambda r, p2, pr2: -p2 * p2 / (8 * c * c) * (1 / m1 ** 3 + 1 / m2 ** 3) - (p2 + pr2) / (2 * m1 * m2 * c * c * r)
H1 = lambda r, p2, pr2: -p2 * p2 / (8 * mu ** 3 * c * c)
pr('=== (A) Darwin dwuch cial: Delta_D = <H2> - <-p^4/(8 mu^3 c^2)> + mu^2/(8 M c^2 J^4) ===')
DD = {}; okk = True
for n in (2, 3):
    for L in ([2, 1.5, 1, 0.5] if n == 2 else [3, 2.5, 2, 1.5, 0.5]):
        J, Lm = mpf(n), mpf(L); h2, e = avg(H2, J, Lm); h1, _ = avg(H1, J, Lm); rec = -mu * mu / (8 * Mt * c * c * J ** 4)
        dd = h2 - h1 - rec; DD[(n, L)] = (float(e), float(dd)); rel = abs(dd / rec); okk &= rel < 1e-12
        an1 = -mu / (2 * c * c) * (1 / (J ** 3 * Lm) - mpf(3) / (4 * J ** 4))
        pr(f"  n {n} L {L}: e {float(e):.4f} | <H2> {float(h2):+.12e} | <H1> {float(h1):+.12e} (anal. {float(an1):+.12e}) | odrzut {float(rec):+.6e} | Delta_D {float(dd):+.3e} Ha = {MHZ(float(dd)):+.3e} MHz (wzgl. {float(rel):.1e})")
pr(f"H1074k: {'TAK' if okk else 'NIE'}")
inc = MHZ(DD[(3, 1.5)][1] - DD[(3, 3)][1]); oka = abs(inc / 23.5 - 1) <= 0.3
pr(f"  n 3: przyrost Delta_D od e 0 do e 0,866 {inc:+.3e} MHz (wymagane 23,5 +- 30 %)"); pr(f"H1074a: {'TAK' if oka else 'NIE'}")
pr('=== (B) R(q) przy n 2 (okna 30-100 %, k -> 0 wazone) ===')
K3 = ('k05', 'k10', 'k20'); okq = False; RQ = {}
for lab, Li, fmt in (('L 2 kolowa', 2.0, 'H3_P_F_H_{ch}_n2_L4_q{q}_{{k}}'), ('L 1 e 0,866', 1.0, 'H1_P_F_H_{ch}_n2_L2_q{q}_{{k}}')):
    for ch in ('F0', 'F1'):
        v = []
        for q in (10, 30, 100):
            g = ser('1065' if q == 10 else '1066', fmt.format(ch=ch, q=q), Li, K3); v.append((MHZ(g['R']), MHZ(g['sR'])))
        RQ[(lab, ch)] = v; d = v[2][0] - v[0][0]; okq |= abs(d) > 5
        p = np.polyfit([10, 30, 100], [x[0] for x in v], 1, w=[1 / max(x[1], 1e-3) for x in v])
        pr(f"  {lab:12s} {ch}: R q 10 / 30 / 100 " + ' / '.join(f"{x[0]:+.3f}+-{x[1]:.3f}" for x in v) + f" MHz | R(100) - R(10) {d:+.3f} | q -> 0 {p[1]:+.3f} MHz, nachylenie {p[0]:+.4f} MHz / q")
for ch in ('F0', 'F1'):
    pr(f"  {ch}: R(L 2) - R(L 1) q 10 / 30 / 100: " + ' / '.join(f"{a[0] - b[0]:+.3f}" for a, b in zip(RQ[('L 2 kolowa', ch)], RQ[('L 1 e 0,866', ch)])) + ' MHz')
pr(f"H1074q: {'TAK' if okq else 'NIE'}")
pr('=== WERDYKTY ===')
for k, v in (('a', oka), ('k', okk), ('q', okq)): pr(f"H1074{k}: {'TAK' if v else 'NIE'}")
