# Audit 982: rules H982b, v, t, s, c + report (pre-registered in prereg982.txt).  Written after the prereg, during the runs.  Pure beat as ../section-981/ana981.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; NF, NR = 2, 8; K = NF * NR; QM_D = 0.7449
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

CH = [('F0', 1.6), ('F1', 1.6), ('pPs', 3.19), ('oPs', 3.19)]
NM = {('F0', '2p'): 'Y_P_P_F_H_F0_n2_L3_q10_k10', ('F0', '2s'): 'Y_L_P_F_H_F0_n2_L1_q10_k40', ('F1', '2p'): 'Y_P_P_F_H_F1_n2_L3_q10_k10', ('F1', '2s'): 'Y_L_P_F_H_F1_n2_L1_q10_k40',
      ('pPs', '2p'): 'Y_P_P_P_P_pPs_n2_L3_q10_k10', ('pPs', '2s'): 'Y_L_P_P_P_pPs_n2_L1_q10_k40', ('oPs', '2p'): 'Y_P_P_P_P_oPs_n2_L3_q10_k10', ('oPs', '2s'): 'Y_L_P_P_P_oPs_n2_L1_q10_k40'}
M978 = {'F0': 0.590897, 'F1': 0.590898, 'pPs': 2.377204, 'oPs': 2.376055}; M978s = 1.380389   # ../section-978/out/ana978.txt (bez symetryzacji)
R = {}
print("=== H982b: RADSYM 0 bajtowo jak local981 (test przed biegami) -- UZUPELNIENIE ===")
print("=== pomiar: <|d12|^2>_k po zrzutach (t = 4000, 8000) ===")
for (ch, st), nm in NM.items():
    r = parse(nm)
    if r is None or r['seed'] is None: print(f"  {ch} {st}: brak"); continue
    res = [beat(r, k) for k in range(K)]; per = [float(np.mean([res[f * NR + a]['d2'] for a in range(NR)])) for f in range(NF)]
    ang = float(np.mean([np.std([res[f * NR + a]['d2'] for a in range(NR)]) / np.mean([res[f * NR + a]['d2'] for a in range(NR)]) for f in range(NF)]))
    m = float(np.mean(per)); R[(ch, st)] = dict(m=m, per=per, w=float(np.mean([x['wp'] for x in res])), w0=res[0]['w0'], C=r['C'])
    x = R[(ch, st)]; print(f"  {ch:3s} {st}: " + ' '.join(f"{v:.6f}" for v in per) + f" | M {m:.6f} | M_k1 / M_k0 {per[1] / per[0]:.4f} | rozrzut po katach {ang:.3f} | w / (E2 - E1) {x['w'] / x['w0']:.5f}")
H = [c for c, _ in CH]; g = lambda c, st: R[(c, st)]['m'] if (c, st) in R else float('nan')
okv = {c: g(c, '2s') / g(c, '2p') <= 0.05 for c in H}
print("=== H982v (GLOWNA V): M(2s) / M(2p) <= 0,05 ===\n  " + ', '.join(f"{c} {g(c, '2s') / g(c, '2p'):.4f}" for c in H))
print("H982v (GLOWNA V): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okv.items()) + f" -> {'TAK' if all(okv.values()) else 'NIE'}")
def tau(c):
    x = R[(c, '2p')]; A = 4 * x['w'] ** 3 * x['m'] / (3 * x['C'] ** 3); return (1 / A * AU_S * 1e9) * (CR / x['C']) ** 3
okt = {c: (c, '2p') in R and 0.9 <= tau(c) / 1.6 <= 1.1 for c in ('F0', 'F1')}
print("=== H982t: tau 2p wodoru w [0,9; 1,1] x 1,600 ns ===\n  " + ', '.join(f"{c} {tau(c):.4f} ns = {tau(c) / 1.6:.4f} x" for c in ('F0', 'F1') if (c, '2p') in R))
print("H982t: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okt.items()) + f" -> {'TAK' if all(okt.values()) else 'NIE'}")
oks = {k: 3.8 <= g(a, '2p') / g(b, '2p') <= 4.2 for k, (a, b) in {'pPs/F0': ('pPs', 'F0'), 'oPs/F1': ('oPs', 'F1')}.items()}
print("=== H982s: Ps / wodor (2p) w [3,8; 4,2] ===\n  " + f"pPs/F0 {g('pPs', '2p') / g('F0', '2p'):.4f}, oPs/F1 {g('oPs', '2p') / g('F1', '2p'):.4f}")
print("H982s: " + ', '.join(f"{k} {'T' if v else 'N'}" for k, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
okc = {k: 0.95 <= g(a, '2p') / g(b, '2p') <= 1.05 for k, (a, b) in {'F1/F0': ('F1', 'F0'), 'oPs/pPs': ('oPs', 'pPs')}.items()}
print("=== H982c: F1 / F0, oPs / pPs (2p) w [0,95; 1,05] ===\n  " + f"F1/F0 {g('F1', '2p') / g('F0', '2p'):.4f}, oPs/pPs {g('oPs', '2p') / g('pPs', '2p'):.4f}")
print("H982c: " + ', '.join(f"{k} {'T' if v else 'N'}" for k, v in okc.items()) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
print("=== RAPORT ===")
for c, ref in CH:
    r = parse(NM[(c, '2p')].replace('Y_', 'Z_', 1))
    if r is None or r['seed'] is None: print(f"  {c}: Z brak"); continue
    res = [beat(r, k) for k in range(K)]; m = float(np.mean([x['d2'] for x in res])); w = float(np.mean([x['wp'] for x in res]))
    A = 4 * w ** 3 * m / (3 * r['C'] ** 3); tz = (1 / A * AU_S * 1e9) * (CR / r['C']) ** 3
    print(f"  {c:3s} RADSYM 2 (2p rzutowane na l 1): M {m:.6f} | M / M(RADSYM 1) {m / g(c, '2p'):.4f} | tau 2p {tz:.4f} ns = {tz / ref:.4f} x {ref}")
for c, ref in CH:
    if (c, '2p') not in R: continue
    sc = 2 if c in ('pPs', 'oPs') else 1
    print(f"  {c:3s}: 2p |d12| {math.sqrt(g(c, '2p')):.4f} (/ {sc} / 0,745 = {math.sqrt(g(c, '2p')) / sc / QM_D:.4f}) | tau 2p {tau(c):.4f} ns = {tau(c) / ref:.4f} x {ref} | M(2p) / M(978) {g(c, '2p') / M978[c]:.4f}"
          + (f" | M(2s) / M(2s 978, F=0) {g(c, '2s') / M978s:.4f}" if c == 'F0' else '') + f" | 2s |d12| {math.sqrt(g(c, '2s')):.4f}")
