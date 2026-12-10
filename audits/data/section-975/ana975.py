# Audit 975: rules H975b, z, c, s + report (pre-registered in prereg975.txt).  Written after the prereg, during the runs.  Pure beat as ../section-974/ana974.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; NF, NR = 7, 8; K = NF * NR; TS = list(range(6000, 30001, 4000)); QM_D = 0.7449
CH = [('F0', 'P_P_F_H_F0_n2_L3_q10_k10', 1.6, 'pomiar: Bickel i Goodman 1966, 1,600 ns'), ('F1', 'P_P_F_H_F1_n2_L3_q10_k10', 1.6, 'pomiar: Bickel i Goodman 1966, 1,600 ns'),
      ('pPs', 'P_P_P_P_pPs_n2_L3_q10_k10', 3.19, 'QM 3,19 ns, brak pomiaru'), ('oPs', 'P_P_P_P_oPs_n2_L3_q10_k10', 3.19, 'QM 3,19 ns, brak pomiaru'),
      ('2s', 'L_P_F_H_F0_n2_L1_q10_k40', None, 'QM: E1 wzbronione')]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r9, seed, C, rw = [], None, None, 0
    for l in open(p):
        if l.startswith('# 969 RD'): r9.append([float(x) for x in l.split()[3:]])
        elif l.startswith('# 968 SEED'): t = l.split(); seed = dict(t=float(t[4]), E1=float(t[6]), E2=float(t[8]))
        elif l.startswith('# 871 '): t = l.split(); C = float(t[t.index('C') + 1])
        elif l.startswith('# 975 RADW'): rw = int(l.split()[3])
    return dict(r9=r9, seed=seed, C=C, rw=rw)
def beat(r, k):
    ts = r['seed']['t']; w0 = r['seed']['E2'] - r['seed']['E1']; rows = [row for row in r['r9'] if row[0] >= ts and len(row) == 2 + 6 * K]
    t = np.array([row[0] for row in rows]); g = lambda c, kk: np.array([row[2 + 3 * kk + c] for row in rows])
    p1 = g(2, k); nrm = 2 * np.sqrt(p1 * (1 - p1)); bx = (g(0, k) - g(0, K + k)) / nrm; by = (g(1, k) - g(1, K + k)) / nrm; tt = t - t[0]
    def pw(w):
        M = np.c_[np.ones_like(tt), np.cos(w * tt), np.sin(w * tt)]; cx = np.linalg.lstsq(M, bx, rcond=None)[0]; cy = np.linalg.lstsq(M, by, rcond=None)[0]
        return (cx[1] ** 2 + cx[2] ** 2 + cy[1] ** 2 + cy[2] ** 2) / 4
    ws = np.linspace(0.8 * w0, 1.2 * w0, 801); P = np.array([pw(w) for w in ws]); i = int(np.argmax(P))
    return dict(wp=ws[i], d2=P[i], w0=w0)
M = {}
print("=== H975b: RADW 0 bajtowo jak local974 (test przed biegami) -- UZUPELNIENIE ===")
print("=== pomiar: <|d12|^2>_k po zrzutach (t = " + ', '.join(str(x) for x in TS) + ") ===")
for ch, base, ref, lab in CH:
    r = parse(base)
    if r is None or r['seed'] is None: print(f"  {ch}: brak"); continue
    res = [beat(r, k) for k in range(K)]; per = [float(np.mean([res[f * NR + a]['d2'] for a in range(NR)])) for f in range(NF)]
    ang = float(np.mean([np.std([res[f * NR + a]['d2'] for a in range(NR)]) / np.mean([res[f * NR + a]['d2'] for a in range(NR)]) for f in range(NF)]))
    m = float(np.mean(per)); wp = float(np.mean([x['wp'] for x in res]))
    M[ch] = dict(per=per, m=m, s=float(np.std(per) / m), m1=float(np.mean(per[:3])), m2=float(np.mean(per[3:])), w=wp, w0=res[0]['w0'], C=r['C'], ang=ang, rw=r['rw'])
    q = M[ch]; print(f"  {ch:3s} (RADW {q['rw']}): " + ' '.join(f"{x:.5f}" for x in per) + f"\n      M {m:.6f} | s = std / M {q['s']:.4f} | M_1 {q['m1']:.6f} M_2 {q['m2']:.6f}"
                     f" (M_1 / M_2 {q['m1'] / q['m2']:.4f}) | rozrzut po katach {ang:.4f} | w szczytu / (E2 - E1) {wp / q['w0']:.5f}")
H = ['F0', 'F1', 'pPs', 'oPs']
okz = {c: c in M and M[c]['s'] <= 0.05 and 0.95 <= M[c]['m1'] / M[c]['m2'] <= 1.05 for c in H}
print("=== H975z (GLOWNA Z): s <= 0,05 i M_1 / M_2 w [0,95; 1,05], 2p ===\nH975z (GLOWNA Z): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okz.items()) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
rc = {'F1/F0': ('F1', 'F0'), 'oPs/pPs': ('oPs', 'pPs')}; okc = {}
for k, (a, b) in rc.items(): okc[k] = a in M and b in M and 0.95 <= M[a]['m'] / M[b]['m'] <= 1.05
print("=== H975c: M(F=1) / M(F=0), M(o-Ps) / M(p-Ps) w [0,95; 1,05] ===\n  " + ', '.join(f"{k} {M[a]['m'] / M[b]['m']:.4f}" for k, (a, b) in rc.items() if a in M and b in M))
print("H975c: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okc.items()) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
rs = {'pPs/F0': ('pPs', 'F0'), 'oPs/F1': ('oPs', 'F1')}; oks = {}
for k, (a, b) in rs.items(): oks[k] = a in M and b in M and 3.8 <= M[a]['m'] / M[b]['m'] <= 4.2
print("=== H975s: M(Ps) / M(wodor) w [3,8; 4,2] (QM 4) ===\n  " + ', '.join(f"{k} {M[a]['m'] / M[b]['m']:.4f}" for k, (a, b) in rs.items() if a in M and b in M))
print("H975s: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
print("=== RAPORT: |d12|, A, tau (srednia po zrzutach i katach) ===")
for ch, base, ref, lab in CH:
    if ch not in M: continue
    q = M[ch]; A = 4 * q['w'] ** 3 * q['m'] / (3 * q['C'] ** 3); tau = (1 / A * AU_S * 1e9) * (CR / q['C']) ** 3; sc = 2 if ch in ('pPs', 'oPs') else 1
    s = f"  {ch:3s}: |d12| {math.sqrt(q['m']):.4f}" + (f" (/ {sc} = {math.sqrt(q['m']) / sc:.4f} wobec QM {QM_D}: {math.sqrt(q['m']) / sc / QM_D:.4f})" if ch != '2s' else '')
    s += f" | w {q['w']:.6e} | A {A:.4e} j.a. | tau {tau:.4f} ns" + (f" / {ref} = {tau / ref:.4f} ({lab})" if ref else f" ({lab})")
    print(s)
if '2s' in M and 'F0' in M: print(f"  2s / 2p (F=0): M(2s) / M(2p) = {M['2s']['m'] / M['F0']['m']:.4f} (QM 0)")
