# Audit 977: rules H977b, g, n, z + report (pre-registered in prereg977.txt).  Written after the prereg, during the runs.  Pure beat as ../section-976/ana976.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; NF, NR = 2, 8; K = NF * NR; QM_D = 0.7449
CF = [('q25s2', 0.25, 2), ('q25s4', 0.25, 4), ('q50s2', 0.5, 2), ('q12s4', 0.125, 4), ('q12s8', 0.125, 8)]
REF = {(0.25, 1): {'F0': 0.469101, 'F1': 0.469114, 'pPs': 2.122905, 'oPs': 2.125997, '2s': 0.483510},   # ../section-976/out/ana976.txt
       (0.5, 1): {'F0': 0.540867, 'F1': 0.540890, 'pPs': 2.444177, 'oPs': 2.452393, '2s': 0.597616},
       (1.0, 1): {'F0': 0.431177, 'F1': 0.431173, 'pPs': 1.956329, 'oPs': 1.948563, '2s': 1.373478}}   # ../section-975/out/ana975.txt
CH = [('F0', 'P_P_F_H_F0_n2_L3_q10_k10', 1.6), ('F1', 'P_P_F_H_F1_n2_L3_q10_k10', 1.6), ('pPs', 'P_P_P_P_pPs_n2_L3_q10_k10', 3.19),
      ('oPs', 'P_P_P_P_oPs_n2_L3_q10_k10', 3.19), ('2s', 'L_P_F_H_F0_n2_L1_q10_k40', None)]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r9, seed, C = [], None, None
    for l in open(p):
        if l.startswith('# 969 RD'): r9.append([float(x) for x in l.split()[3:]])
        elif l.startswith('# 968 SEED'): t = l.split(); seed = dict(t=float(t[4]), E1=float(t[6]), E2=float(t[8]))
        elif l.startswith('# 871 '): t = l.split(); C = float(t[t.index('C') + 1])
    return dict(r9=r9, seed=seed, C=C)
def beat(r, k):
    ts = r['seed']['t']; w0 = r['seed']['E2'] - r['seed']['E1']; rows = [row for row in r['r9'] if row[0] >= ts and len(row) == 2 + 6 * K]
    t = np.array([row[0] for row in rows]); g = lambda c, kk: np.array([row[2 + 3 * kk + c] for row in rows])
    p1 = g(2, k); nrm = 2 * np.sqrt(p1 * (1 - p1)); bx = (g(0, k) - g(0, K + k)) / nrm; by = (g(1, k) - g(1, K + k)) / nrm; tt = t - t[0]
    def pw(w):
        M = np.c_[np.ones_like(tt), np.cos(w * tt), np.sin(w * tt)]; cx = np.linalg.lstsq(M, bx, rcond=None)[0]; cy = np.linalg.lstsq(M, by, rcond=None)[0]
        return (cx[1] ** 2 + cx[2] ** 2 + cy[1] ** 2 + cy[2] ** 2) / 4
    ws = np.linspace(0.8 * w0, 1.2 * w0, 801); P = np.array([pw(w) for w in ws]); i = int(np.argmax(P))
    return dict(wp=ws[i], d2=P[i], w0=w0)
R = {}
print("=== H977b: RADSUB 1 = local976 bajtowo; RADSUB 2 dynamika bajtowo (test przed biegami) -- UZUPELNIENIE ===")
print("=== pomiar: <|d12|^2>_k po zrzutach (t = 4000, 8000), M(q, RADSUB) ===")
for ch, base, ref in CH:
    for cn, q, sb in CF:
        r = parse(f'{cn}_{base}')
        if r is None or r['seed'] is None: print(f"  {ch} {cn}: brak"); continue
        res = [beat(r, k) for k in range(K)]; per = [float(np.mean([res[f * NR + a]['d2'] for a in range(NR)])) for f in range(NF)]
        m = float(np.mean(per)); R[(ch, q, sb)] = dict(m=m, per=per, w=float(np.mean([x['wp'] for x in res])), w0=res[0]['w0'], C=r['C'])
        x = R[(ch, q, sb)]; rf = REF.get((q, 1), {}).get(ch)
        print(f"  {ch:3s} q {q:.3f} RADSUB {sb}: " + ' '.join(f"{v:.5f}" for v in per) + f" | M {m:.6f} | M_k1 / M_k0 {per[1] / per[0]:.4f}"
              + (f" | M / M(q, 1) {m / rf:.4f}" if rf else '') + f" | M / M(1, 1) {m / REF[(1.0, 1)][ch]:.4f} | w / (E2 - E1) {x['w'] / x['w0']:.5f}")
H = ['F0', 'F1', 'pPs', 'oPs']; g = lambda c, q, s: R[(c, q, s)]['m'] if (c, q, s) in R else float('nan')
okg = {c: abs(g(c, .25, 4) / g(c, .25, 2) - 1) <= 0.05 and abs(g(c, .125, 8) / g(c, .125, 4) - 1) <= 0.05 for c in H}
print("=== H977g: |M(1/4, 4) / M(1/4, 2) - 1| <= 0,05 i |M(1/8, 8) / M(1/8, 4) - 1| <= 0,05 ===\n  " + ', '.join(f"{c} {g(c, .25, 4) / g(c, .25, 2):.4f} / {g(c, .125, 8) / g(c, .125, 4):.4f}" for c in H))
print("H977g: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okg.items()) + f" -> {'TAK' if all(okg.values()) else 'NIE'}")
okn = {c: abs(g(c, .125, 8) / g(c, .25, 4) - 1) <= 0.05 for c in H}
print("=== H977n (GLOWNA N): |M(1/8, 8) / M(1/4, 4) - 1| <= 0,05 ===\n  " + ', '.join(f"{c} {g(c, .125, 8) / g(c, .25, 4):.4f}" for c in H))
print("H977n (GLOWNA N): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okn.items()) + f" -> {'TAK' if all(okn.values()) else 'NIE'}")
okz = {c: (c, .125, 8) in R and abs(R[(c, .125, 8)]['per'][1] / R[(c, .125, 8)]['per'][0] - 1) <= 0.05 for c in H}
print("H977z: " + ', '.join(f"{c} {R[(c, .125, 8)]['per'][1] / R[(c, .125, 8)]['per'][0]:.4f} {'T' if okz[c] else 'N'}" for c in H if (c, .125, 8) in R) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
print("=== RAPORT ===")
for c in H + ['2s']:
    print(f"  {c:3s}: M(1/4, 1) / M(1/4, 4) {REF[(0.25, 1)][c] / g(c, .25, 4):.4f} | M(1/2, 2) / M(1/2, 1) {g(c, .5, 2) / REF[(0.5, 1)][c]:.4f}")
for ch, base, ref in CH:
    sc = 2 if ch in ('pPs', 'oPs') else 1
    for cn, q, sb in CF:
        if (ch, q, sb) not in R: continue
        x = R[(ch, q, sb)]; A = 4 * x['w'] ** 3 * x['m'] / (3 * x['C'] ** 3); tau = (1 / A * AU_S * 1e9) * (CR / x['C']) ** 3
        print(f"  {ch:3s} q {q:.3f} RADSUB {sb}: |d12| {math.sqrt(x['m']):.4f}" + (f" d {math.sqrt(x['m']) / sc / QM_D:.4f} | tau {tau:.4f} ns = {tau / ref:.4f} x {ref}" if ref else f" | M(2s) / M(2p F0) {x['m'] / g('F0', q, sb):.4f}"))
for cn, q, sb in CF:
    print(f"  q {q:.3f} RADSUB {sb}: F1 / F0 {g('F1', q, sb) / g('F0', q, sb):.4f}, oPs / pPs {g('oPs', q, sb) / g('pPs', q, sb):.4f}, pPs / F0 {g('pPs', q, sb) / g('F0', q, sb):.4f}, oPs / F1 {g('oPs', q, sb) / g('F1', q, sb):.4f}")
