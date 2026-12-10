# Audit 970: rules H970b, z, c + report (pre-registered in prereg970.txt).  Written after the prereg, during the runs.
# Pure beat from +/- seeds: b(t) = [d+(t) - d-(t)] / (2 sqrt(p1 (1 - p1))) in [TSEED, TSEED + RDW]; fit c0 + a cos wt + b sin wt; |d12|^2 = sum / 4.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; HA_EV = 27.211386245988
ROTS = [0, 45, 90, 135, 180, 225, 270, 315]; S0S = [0.003, 0.01, 0.03]; K = len(ROTS) * len(S0S); kidx = lambda ir, js: ir * len(S0S) + js
RUNS = [('F0', 'P_P_F_H_F0_n2_L3_q10_k10'), ('F1', 'P_P_F_H_F1_n2_L3_q10_k10'), ('pPs', 'P_P_P_P_pPs_n2_L3_q10_k10'), ('oPs', 'P_P_P_P_oPs_n2_L3_q10_k10'), ('2s', 'L_P_F_H_F0_n2_L1_q10_k40')]
QM = {'F0': (0.745, 1.595), 'F1': (0.745, 1.595), 'pPs': (1.49, 3.19), 'oPs': (1.49, 3.19), '2s': (0.0, None)}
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
    ws = np.linspace(0.8 * w0, 1.2 * w0, 2001); P = np.array([pw(w) for w in ws]); i = int(np.argmax(P))
    return dict(wp=ws[i], w0=w0, d2=P[i], p1m=p1.mean())
R = {}
for ch, nm in RUNS:
    r = parse(nm)
    if r is None or r['seed'] is None: print(f"  {ch}: brak"); continue
    R[ch] = dict(res=[beat(r, k) for k in range(K)], C=r['C'])
print("=== H970b: kontrola programu (testy przed biegami) -- UZUPELNIENIE ===")
print("=== per bieg i wielkosc: |d12|^2 (czyste dudnienie +/-) po katach, srednia, rozrzut, <p1>, w / (E2 - E1) ===")
AV = {}
for ch in R:
    for js, s0 in enumerate(S0S):
        rs = [R[ch]['res'][kidx(ir, js)] for ir in range(len(ROTS))]; v = [a['d2'] for a in rs]; m = float(np.mean(v)); AV[(ch, s0)] = m
        wv = [a['wp'] / a['w0'] for a in rs]
        print(f"  {ch:3s} s0 {s0:5.3f}: " + ' '.join(f"{x:.4f}" for x in v) + f" | srednia {m:.5f} | rozrzut {(max(v) - min(v)) / m:.3f} | <p1> {np.mean([a['p1m'] for a in rs]):.2e} | w / (E2 - E1) {min(wv):.5f} - {max(wv):.5f}")
okz = {ch: (ch, 0.003) in AV and 0.97 <= AV[(ch, 0.003)] / AV[(ch, 0.01)] <= 1.03 for ch in ('F0', 'F1', 'pPs', 'oPs')}
print("=== H970z: <|d12|^2>(0,003) / (0,01) w [0,97; 1,03] (2p) ===")
print('  ' + ', '.join(f"{c} {AV[(c, 0.003)] / AV[(c, 0.01)]:.4f} (0,01 / 0,03 {AV[(c, 0.01)] / AV[(c, 0.03)]:.4f})" for c in okz if (c, 0.003) in AV))
print(f"H970z: " + ', '.join(f"{c} {'T' if okz[c] else 'N'}" for c in okz) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
rp = AV[('pPs', 0.003)] / AV[('oPs', 0.003)] if ('pPs', 0.003) in AV and ('oPs', 0.003) in AV else None
rh = AV[('F1', 0.003)] / AV[('F0', 0.003)] if ('F1', 0.003) in AV and ('F0', 0.003) in AV else None
okc = rp is not None and rh is not None and 0.9 <= rp <= 1.1 and 0.9 <= rh <= 1.1
print("=== H970c (GLOWNA C): przy 0,003 p-Ps / o-Ps i F=1 / F=0 w [0,9; 1,1] ===")
print(f"  p-Ps / o-Ps {rp:.4f}, F=1 / F=0 {rh:.4f}" if rp and rh else "  brak"); print(f"H970c (GLOWNA C): {'TAK' if okc else 'NIE'}")
print("=== RAPORT: tau z <|d12|^2> przy 0,003 (srednia po 8 katach) ===")
for ch in R:
    a0 = R[ch]['res'][kidx(0, 0)]; C = R[ch]['C']; A = 4 * a0['wp'] ** 3 * AV[(ch, 0.003)] / (3 * C ** 3); tau = (1 / A * AU_S * 1e9) * (CR / C) ** 3
    q = QM[ch]; ev = a0['wp'] * HA_EV
    print(f"  {ch:3s}: |d12| {math.sqrt(AV[(ch, 0.003)]):.4f} (QM {q[0]}) | A {A:.4e} j.a. | tau {tau:.4f} ns" + (f" / 1,600 (Bickel i Goodman 1966) = {tau / 1.6:.4f}" if ch in ('F0', 'F1') else (f" / 3,19 (QM) = {tau / 3.19:.4f}" if q[1] else ' (QM: wzbronione)'))
          + f" | linia {ev:.5f} eV = {1239.84198 / ev:.4f} nm")
if '2s' in R and 'F0' in R: print(f"  2s -> 1s / 2p (0,003): {AV[('2s', 0.003)] / AV[('F0', 0.003)]:.4f}")
