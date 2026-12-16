# Audit 1094: rules H1094h, l, j, d, x, c, m (prereg1094.txt).  Level reading: EJs, rule 1068 (meas of ana911), n 2; prediction out/pred1094.json (before the runs).
import os, json, math, numpy as np
D94 = os.path.dirname(os.path.abspath(__file__)); P68 = os.path.join(D94, '..', 'section-1068', 'ana1068.py')
src = open(P68).read(); src = src[:src.index('ARC = {}')]; __file__ = P68; exec(src)
D = D94; R_ = os.path.join(D, 'out', 'runs'); PJ = json.load(open(os.path.join(D, 'out', 'pred1094.json'))); H = {}
def load(lines):
    h, c, st = _load(lines); c = dict(c); c['EJ'] = c['EJs']; return h, c, st
def cl_p(h, L):
    MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT; c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT
    return mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2) * h['MS1'] * c1 / h['M1']
def one(nm, Li):
    lines = open(os.path.join(R_, nm + '.txt')).read().splitlines(); r = meas(nm, lines, n, Li, 0); h, c, st = load(lines); m = len(c['t']); k0 = int(.8 * m); dJ = h['MS1'] * c['Phi1'][k0:].mean() / (2 * math.pi)
    r.update(Er=r['D'] + r['mu'] / n ** 3 * dJ, h=h, pp=np.ptp(c['L'][m // 2:]), p=c['dtheta-2pi'][k0:].mean() / (2 * math.pi), ok=not st and abs(r['dr']) < 1e-6 and abs(r['Lk'] / Li - 1) <= 1e-2 and abs(r['dL']) <= 3e-5); return r
RR = {(a, ch, k): one(f'{a}_P_F_H_{ch}_n2_L{2 if a != "D" else 4}_q{100 if a == "C" else 10}_{k}', 1.0 if a != 'D' else 2.0) for ch in ('F0', 'F1') for a, k in (('A', 'k05'), ('A', 'k10'), ('B', 'k05'), ('C', 'k05'), ('D', 'k05'), ('D', 'k10'))}
PB = {('A', 'k05'): PJ['B']['A_q10_k05'], ('A', 'k10'): PJ['B']['A_q10_k10'], ('B', 'k05'): PJ['B']['B_q10_k05'], ('C', 'k05'): PJ['B']['C_q100_k05']}
pr('=== H1094h / l / j: punkt blokady (bieg / prognoza) ==='); H['h'] = all(r['ok'] for r in RR.values()); H['l'] = H['j'] = True
for (a, ch, k), r in sorted(RR.items()):
    Li = 2 if a == 'D' else 1; q = PB.get((a, k)); Lp, Jp = (q['L'], q['J']) if q else (PJ['yc'], PJ['yc']); Lo, Jo = r['Lk'] - Li, r['Jt'] - 2; gl = abs(Lo - Lp) <= 1e-5; gj = abs(Jo - Jp) <= 3e-6
    H['l'] &= gl; H['j'] &= gj; pr(f"  {a} {ch} {k}: L {Lo:+.3e} / {Lp:+.3e} {'T' if gl else 'N'} | J {Jo:+.3e} / {Jp:+.3e} {'T' if gj else 'N'} | p-p L {r['pp']:.1e} | p {r['p']:+.3e}" + (f" / {q['p']:+.3e}" if q else '') + f" | ncyc {r['ncyc']} {'' if r['ok'] else 'NIEUSTALONY'}")
pr('=== odchylka rozszczepienia 2P3/2 - 2P1/2 od Diraca + protonu [MHz] (bieg / prognoza) ==='); H['d'] = H['c'] = True; V = {}
def dev(ch, a, k, kd):
    x, y = RR[('D', ch, kd)], RR[(a, ch, k)]; pd = PRED + cl_p(x['h'], 2.0) - cl_p(y['h'], 1.0); return MHZ(x['Er'] - y['Er'] - pd), MHZ(pd)
for ch in ('F0', 'F1'):
    a5, pd = dev(ch, 'A', 'k05', 'k05'); a1, _ = dev(ch, 'A', 'k10', 'k10'); b, _ = dev(ch, 'B', 'k05', 'k05'); cc, _ = dev(ch, 'C', 'k05', 'k05'); a0 = 2 * a5 - a1; V[ch] = a0 + pd
    for key, o, p, tol in (('A k05', a5, PJ['B']['A_q10_k05']['tot'], 0.5), ('A k10', a1, PJ['B']['A_q10_k10']['tot'], 0.5), ('A k->0', a0, PJ['k0'], 1.0), ('B k05', b, PJ['B']['B_q10_k05']['tot'], 0.5), ('C k05', cc, PJ['B']['C_q100_k05']['tot'], 0.5)):
        g = abs(o - p) <= tol; H['c' if key[0] == 'C' else 'd'] &= g; pr(f"  {ch} {key}: {o:+.3f} / {p:+.3f} | roznica {o - p:+.3f} (prog {tol}) {'T' if g else 'N'}")
    pr(f"  {ch}: rozszczepienie k -> 0 {V[ch]:.3f} MHz = {CM(V[ch]):.5f} cm = {MZ2E(V[ch]):.5f} ueV (Dirac + proton {pd:.3f})")
m = (V['F0'] + V['F1']) / 2; e = m / HAG - 1; sw = [dev(c, 'A', 'k05', 'k05')[0] - dev(c, 'B', 'k05', 'k05')[0] for c in ('F0', 'F1')]; H['x'] = all(abs(x - (PJ['B']['A_q10_k05']['tot'] - PJ['B']['B_q10_k05']['tot'])) <= .5 for x in sw); pr('=== H1094x: XROT 1 - XROT 0 (k 0,5): ' + ' / '.join(f'{x:+.3f}' for x in sw) + f" MHz, prognoza {PJ['B']['A_q10_k05']['tot'] - PJ['B']['B_q10_k05']['tot']:+.3f} ==="); H['m'] = abs(m / MHZ(PRED) - 1) <= 3e-4
pr(f"=== srednia F {m:.3f} MHz = {CM(m):.5f} cm = {MZ2E(m):.5f} ueV | / Dirac (bez a_e) {m / MHZ(PRED):.6f} | wobec pomiaru 10 969,045(15) MHz (Hagley, Pipkin 1994) {e:+.3e} ({m - HAG:+.3f} MHz) ===")
pr('=== WERDYKTY ===')
for k in 'hljdxcm': pr(f"H1094{k}: {'TAK' if H[k] else 'NIE'}")
