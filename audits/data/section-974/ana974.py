# Audit 974: rules H974b, t, z + report (pre-registered in prereg974.txt).  Written after the prereg, during the runs.  Pure beat as ../section-970/ana970.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; NF, NR = 13, 8; K = NF * NR; TS = list(range(6000, 30001, 2000))
CH = [('F0', 'P_F_H_F0_n2_L3_q10_k10', 1.6, 'Bickel i Goodman 1966: 1,600 ns'), ('oPs', 'P_P_P_oPs_n2_L3_q10_k10', 3.19, 'QM 3,19 ns')]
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
    return dict(wp=ws[i], d2=P[i])
M = {}
print("=== H974b: bez list bajtowo jak local972 (test przed biegami) -- UZUPELNIENIE ===")
for ch, base, ref, lab in CH:
    for ts in (1000, 30000):
        r = parse(f"T{ts}_{base}")
        if r is None or r['seed'] is None: print(f"  {ch} TSEED {ts}: brak"); continue
        res = [beat(r, k) for k in range(K)]; per = [float(np.mean([res[f * NR + a]['d2'] for a in range(NR)])) for f in range(NF)]
        m = float(np.mean(per)); M[(ch, ts)] = dict(per=per, m=m, m1=float(np.mean(per[:6])), m2=float(np.mean(per[6:])), w=res[0]['wp'], C=r['C'])
        print(f"  {ch:3s} TSEED {ts:5d}: <|d12|^2>_k (zrzut t = " + ', '.join(str(x) for x in TS) + "):\n      " + ' '.join(f"{x:.4f}" for x in per)
              + f"\n      M {m:.5f} | std / M {np.std(per) / m:.3f} | M_1 {M[(ch, ts)]['m1']:.5f} M_2 {M[(ch, ts)]['m2']:.5f} (M_1 / M_2 {M[(ch, ts)]['m1'] / M[(ch, ts)]['m2']:.4f})")
okt = {ch: (ch, 1000) in M and (ch, 30000) in M and 0.95 <= M[(ch, 30000)]['m'] / M[(ch, 1000)]['m'] <= 1.05 for ch, *_ in CH}
print("=== H974t: M(TSEED 3e4) / M(TSEED 1000) w [0,95; 1,05] ===")
print('  ' + ', '.join(f"{ch} {M[(ch, 30000)]['m'] / M[(ch, 1000)]['m']:.4f}" for ch, *_ in CH if (ch, 1000) in M and (ch, 30000) in M))
print(f"H974t: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okt.items()) + f" -> {'TAK' if all(okt.values()) else 'NIE'}")
okz = {ch: (ch, 30000) in M and 0.95 <= M[(ch, 30000)]['m1'] / M[(ch, 30000)]['m2'] <= 1.05 for ch, *_ in CH}
print(f"=== H974z (GLOWNA Z): M_1 / M_2 (TSEED 3e4) w [0,95; 1,05] ===\nH974z (GLOWNA Z): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okz.items()) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
print("=== RAPORT: tau z M (TSEED 3e4) ===")
for ch, base, ref, lab in CH:
    if (ch, 30000) not in M: continue
    q = M[(ch, 30000)]; A = 4 * q['w'] ** 3 * q['m'] / (3 * q['C'] ** 3); tau = (1 / A * AU_S * 1e9) * (CR / q['C']) ** 3
    print(f"  {ch}: |d12| {math.sqrt(q['m']):.4f} | A {A:.4e} j.a. | tau {tau:.4f} ns / {ref} = {tau / ref:.4f} ({lab})")
