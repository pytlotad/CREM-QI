# Audit 1142: rules H1142p, H1142f, H1142c (prereg1142.txt).  Same reading as ana1098.py (read() of ana1097.py), runs at k 1.0; REF = extracted 1096 runs.
# Corrected program: anomalous part with mu^2 (AE of ana1097 times mu).  Threshold 0.5 MHz; also the 1098 threshold 2 MHz reported.
import os
D = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D, '..', 'section-1097', 'ana1097.py'); s = open(P).read().replace('os.path.abspath(__file__)', repr(os.path.abspath(P)))
exec(s[:s.index("CH, KS = ")]); R_ = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); H = {}
AE2 = lambda n, L, sg: mu * AE(n, L, sg)
SZ = lambda n, L: HA * float(ES(n - L, L)); Z = read(R_, 'Z_n2_L3_q10_k10', 2, 1.5, 0.); EZ = Z['cor']; H['c'] = Z['ok'] and abs(Z['L']) <= 3e-3
pr(f"bez spinu: L - 3/2 {Z['L']:+.3e} J - 2 {Z['J']:+.3e} ruch atomu {Z['cm']:+.4f} MHz {'ust.' if Z['ok'] else 'NIEUSTALONY'}"); E = {}
ST = {'A': (1., -.5, '2P1/2', 'L2'), 'D': (2., .5, '2P3/2', 'L4')}
for a, (L, sg, nm, t) in ST.items():
    for ch in ('F0', 'F1'):
        f = f'{a}_P_F_H_{ch}_n2_{t}_q10_k10'; x = read(R_, f'g1a2_{f}', 2, L, sg); r = read(REF, 'G5_' + f, 2, L, sg)
        base = r['cor'] + AE2(2, L, sg) - r['pr']; dJ = HA * mu / 8 * (x['J'] - r['J']); E[a, ch] = base + x['cor'] - r['cor'] + dJ; H['c'] &= x['ok'] and abs(x['L']) <= 3e-3
        pr(f"{nm} {ch}: L - {L:.0f} {x['L']:+.3e} | zmiana D {x['cor'] - r['cor']:+.3f}, z J {dJ:+.3f} MHz | {'ust.' if x['ok'] else 'NIEUSTALONY'}")
pr('=== H1142p (GLOWNA): poziom przy g = 1 minus poziom bez spinu [MHz], prognoza z mu^2 ==='); H['p'] = H['f'] = H['c']
for ch in ('F0', 'F1'):
    for a, (L, sg, nm, t) in ST.items():
        v = E[a, ch] - EZ; pd = SZ(2, L) - SZ(2, 1.5) + AE2(2, L, sg) / a_e * -.5; ok = abs(v - pd) <= 0.5; H['p'] &= ok; H['f'] &= abs(v) <= 2
        pr(f"  {nm} {ch}: bieg {v:+.3f} = {v*4.135667696e-3:+.6f} ueV | prognoza {pd:+.3f} | roznica {v - pd:+.3f} {'T' if ok else 'N'} | prog 1098 (|v| <= 2): {'T' if abs(v) <= 2 else 'N'}")
pr('=== WERDYKTY ===')
for k in 'cpf': pr(f"H1142{k}: {'TAK' if H[k] else 'NIE'}")
