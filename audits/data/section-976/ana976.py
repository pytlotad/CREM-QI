# Audit 976: rules H976b, w, z, s + report (pre-registered in prereg976.txt).  Written after the prereg, during the runs.  Pure beat as ../section-975/ana975.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; NF, NR = 3, 8; K = NF * NR; QM_D = 0.7449
QS = [('q25', 0.25), ('q50', 0.5), ('q75', 0.75)]
M975 = {'F0': 0.431177, 'F1': 0.431173, 'pPs': 1.956329, 'oPs': 1.948563, '2s': 1.373478}   # ../section-975/out/ana975.txt (q = 1)
CH = [('F0', 'P_P_F_H_F0_n2_L3_q10_k10', 1.6), ('F1', 'P_P_F_H_F1_n2_L3_q10_k10', 1.6), ('pPs', 'P_P_P_P_pPs_n2_L3_q10_k10', 3.19),
      ('oPs', 'P_P_P_P_oPs_n2_L3_q10_k10', 3.19), ('2s', 'L_P_F_H_F0_n2_L1_q10_k40', None)]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r9, seed, C, wc = [], None, None, None
    for l in open(p):
        if l.startswith('# 969 RD'): r9.append([float(x) for x in l.split()[3:]])
        elif l.startswith('# 968 SEED'): t = l.split(); seed = dict(t=float(t[4]), E1=float(t[6]), E2=float(t[8]))
        elif l.startswith('# 871 '): t = l.split(); C = float(t[t.index('C') + 1])
        elif l.startswith('# 976 RADWC'): wc = float(l.split()[3])
    return dict(r9=r9, seed=seed, C=C, wc=wc)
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
print("=== H976b: RADWC nieustawione = local975, RADWC = W = nieustawione, bajtowo (test przed biegami) -- UZUPELNIENIE ===")
print("=== pomiar: <|d12|^2>_k po zrzutach (t = 6000, 12000, 18000), M(q); q = 1 z 975 ===")
for ch, base, ref in CH:
    for qn, q in QS:
        r = parse(f'{qn}_{base}')
        if r is None or r['seed'] is None: print(f"  {ch} {qn}: brak"); continue
        res = [beat(r, k) for k in range(K)]; per = [float(np.mean([res[f * NR + a]['d2'] for a in range(NR)])) for f in range(NF)]
        m = float(np.mean(per)); R[(ch, q)] = dict(m=m, s=float(np.std(per) / m), w=float(np.mean([x['wp'] for x in res])), w0=res[0]['w0'], C=r['C'], wc=r['wc'])
        x = R[(ch, q)]; print(f"  {ch:3s} q {q:.2f} (RADWC {x['wc']}): " + ' '.join(f"{v:.5f}" for v in per) + f" | M {m:.6f} | s {x['s']:.4f} | M / M(1) {m / M975[ch]:.4f} | w / (E2 - E1) {x['w'] / x['w0']:.5f}")
H = ['F0', 'F1', 'pPs', 'oPs']
okw = {c: (c, 0.25) in R and abs(R[(c, 0.25)]['m'] / M975[c] - 1) > 0.05 for c in H}
print("=== H976w (GLOWNA W): |M(1/4) / M(1) - 1| > 0,05 ===\n  " + ', '.join(f"{c} {R[(c, 0.25)]['m'] / M975[c] - 1:+.4f}" for c in H if (c, 0.25) in R))
print("H976w (GLOWNA W): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okw.items()) + f" -> {'TAK' if all(okw.values()) else 'NIE'}")
okz = {c: (c, 0.25) in R and R[(c, 0.25)]['s'] <= 0.05 for c in H}
print("=== H976z: std / M po zrzutach <= 0,05 przy q = 1/4 ===\nH976z: " + ', '.join(f"{c} {R[(c, 0.25)]['s']:.4f} {'T' if okz[c] else 'N'}" for c in H if (c, 0.25) in R) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
rs = {'pPs/F0': ('pPs', 'F0'), 'oPs/F1': ('oPs', 'F1')}; oks = {k: (a, 0.25) in R and (b, 0.25) in R and 3.8 <= R[(a, 0.25)]['m'] / R[(b, 0.25)]['m'] <= 4.2 for k, (a, b) in rs.items()}
print("=== H976s: M(Ps) / M(wodor) przy q = 1/4 w [3,8; 4,2] ===\nH976s: " + ', '.join(f"{k} {R[(a, 0.25)]['m'] / R[(b, 0.25)]['m']:.4f} {'T' if oks[k] else 'N'}" for k, (a, b) in rs.items() if (a, 0.25) in R and (b, 0.25) in R) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
print("=== RAPORT: d(q) = |d12| / QM (Ps / 2), tau(q); ekstrapolacja M = a + b q^2 ===")
for ch, base, ref in CH:
    qs, ms = [], []
    for qn, q in QS:
        if (ch, q) in R: qs.append(q); ms.append(R[(ch, q)]['m'])
    qs.append(1.0); ms.append(M975[ch]); sc = 2 if ch in ('pPs', 'oPs') else 1
    for q, m in zip(qs, ms):
        x = R.get((ch, q), R.get((ch, 0.25))); A = 4 * x['w'] ** 3 * m / (3 * x['C'] ** 3); tau = (1 / A * AU_S * 1e9) * (CR / x['C']) ** 3
        print(f"  {ch:3s} q {q:.2f}: |d12| {math.sqrt(m):.4f}" + (f" d {math.sqrt(m) / sc / QM_D:.4f} | tau {tau:.4f} ns = {tau / ref:.4f} x {ref}" if ref else f" | M(2s) / M(2p F0, q) {m / (R[('F0', q)]['m'] if q < 1 else M975['F0']):.4f}"))
    if len(qs) == 4:
        b, a = np.polyfit(np.array(qs) ** 2, ms, 1); x = R[(ch, 0.25)]; A = 4 * x['w'] ** 3 * a / (3 * x['C'] ** 3); tau = (1 / A * AU_S * 1e9) * (CR / x['C']) ** 3
        print(f"  {ch:3s} q -> 0: M {a:.6f} (b {b:+.6f})" + (f" d {math.sqrt(a) / sc / QM_D:.4f} | tau {tau:.4f} ns = {tau / ref:.4f} x {ref}" if ref else ''))
for a, b in (('F1', 'F0'), ('oPs', 'pPs')):
    print(f"  {a} / {b}: " + ', '.join(f"q {q:.2f} {R[(a, q)]['m'] / R[(b, q)]['m']:.4f}" for _, q in QS if (a, q) in R and (b, q) in R))
