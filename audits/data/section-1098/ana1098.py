# Audit 1098 part B: rules H1098c, d, e (prereg1098.txt).  Levels by the fixed reading of 1097 (read() of ana1097.py, centre-of-mass growth removed).
# The anomalous phase acts through J: E(g = 1) = E(archive 1096, g = 2.0023; its a_e phase AE) + [D - D_arch] + (mu / n^3) [J - J_arch];  proton term PR removed.
# REF = directory with the extracted runs of 1096;  RUNS overrides out/runs
import os, sys
D98 = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D98, '..', 'section-1097', 'ana1097.py'); s = open(P).read().replace('os.path.abspath(__file__)', repr(os.path.abspath(P)))
exec(s[:s.index("CH, KS = ")]); R_ = os.environ.get('RUNS', os.path.join(D98, 'out', 'runs')); H = {}
SZ = lambda n, L: HA * float(ES(n - L, L)); Z = read(R_, 'Z_n2_L3_q10_k05', 2, 1.5, 0.); EZ = Z['cor']; H['c'] = Z['ok'] and abs(Z['L']) <= 3e-3
pr(f"bez spinu: L - 3/2 {Z['L']:+.3e} J - 2 {Z['J']:+.3e} ruch atomu {Z['cm']:+.4f} MHz {'ust.' if Z['ok'] else 'NIEUSTALONY'}"); E = {}
ST = {'A': (1., -.5, '2P1/2', 'L2'), 'D': (2., .5, '2P3/2', 'L4')}
for q in (2, 1):
    for a, (L, sg, nm, t) in ST.items():
        for ch in ('F0', 'F1'):
            f = f'{a}_P_F_H_{ch}_n2_{t}_q10_k05'; x = read(R_, f'g1a{q}_{f}', 2, L, sg); r = read(REF, 'G5_' + f, 2, L, sg)   # J columns: same subtraction in both, so the difference is the run's
            base = r['cor'] + AE(2, L, sg) - r['pr']; dJ = HA * mu / 8 * (x['J'] - r['J']); e = base + x['cor'] - r['cor'] + dJ; E[q, a, ch] = e; H['c'] &= x['ok'] and abs(x['L']) <= 3e-3
            E[q, a, ch, 'x'] = (x['cor'] - r['cor'], dJ); E[0, a, ch] = r['cor'] - r['pr']; pr(f"AEPSI {q} {nm} {ch}: L - {L:.0f} {x['L']:+.3e} (archiwum {r['L']:+.3e}) | zmiana D {x['cor'] - r['cor']:+.3f}, z J {dJ:+.3f} MHz | {'ust.' if x['ok'] else 'NIEUSTALONY'}")
pr('=== H1098d (GLOWNA D), H1098e: poziom przy g = 1 wobec poziomu bez spinu [MHz] ==='); H['d'] = H['e'] = H['c']
for ch in ('F0', 'F1'):
    for a, (L, sg, nm, t) in ST.items():
        v = {q: E[q, a, ch] - EZ for q in (0, 2, 1)}; pd = {0: SZ(2, L) - SZ(2, 1.5), 2: SZ(2, L) - SZ(2, 1.5) + AE(2, L, sg) / a_e * -.5}; pd[1] = SZ(2, L) - SZ(2, 1.5) + AE(2, L, sg) / a_e * -.5 * (L - sg) / L
        g = abs(v[2]) <= 2; e = abs(v[1]) >= 1000; H['d'] &= g; H['e'] &= e
        pr(f"  {nm} {ch}: g = 2 (geometria) {v[0]:+.3f} (prognoza {pd[0]:+.3f}) | g = 1, f = L/(L - s): {v[2]:+.3f} (prognoza {pd[2]:+.3f}) {'T' if g else 'N'} | g = 1, f = 1: {v[1]:+.3f} (prognoza {pd[1]:+.3f}) {'T' if e else 'N'}")
pr('=== WERDYKTY ===')
for k in 'cde': pr(f"H1098{k}: {'TAK' if H[k] else 'NIE'}")
