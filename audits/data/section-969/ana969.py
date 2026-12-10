# Audit 969: rules H969b, z, o, c + report (pre-registered in prereg969.txt).  Written after the prereg, during the runs.  Fit as ../section-968/ana968.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; HA_EV = 27.211386245988
ROTS = [0, 45, 90, 135, 180, 225, 270, 315]; S0S = [0.03, 0.1, 0.3]; K = len(ROTS) * len(S0S); kidx = lambda ir, js: ir * len(S0S) + js
RUNS = [('F0', 'P_P_F_H_F0_n2_L3_q10_k10'), ('F1', 'P_P_F_H_F1_n2_L3_q10_k10'), ('pPs', 'P_P_P_P_pPs_n2_L3_q10_k10'), ('oPs', 'P_P_P_P_oPs_n2_L3_q10_k10'), ('2s', 'L_P_F_H_F0_n2_L1_q10_k40')]
QM = {'F0': (0.745, 1.595), 'F1': (0.745, 1.595), 'pPs': (1.49, 3.19), 'oPs': (1.49, 3.19), '2s': (0.0, None)}
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r8, r9, seed, C = [], [], None, None
    for l in open(p):
        if l.startswith('# 969 RD'): r9.append([float(x) for x in l.split()[3:]])
        elif l.startswith('# 968 RD'): r8.append([float(x) for x in l.split()[3:8]])
        elif l.startswith('# 968 SEED'): t = l.split(); seed = dict(t=float(t[4]), E1=float(t[6]), E2=float(t[8]))
        elif l.startswith('# 871 '): t = l.split(); C = float(t[t.index('C') + 1])
    return dict(r8=np.array(r8), r9=r9, seed=seed, C=C)
def fitw(tt, xx, yy, w):
    M = np.c_[np.ones_like(tt), tt, np.cos(w * tt), np.sin(w * tt)]
    cx = np.linalg.lstsq(M, xx, rcond=None)[0]; cy = np.linalg.lstsq(M, yy, rcond=None)[0]
    return (cx[2] ** 2 + cx[3] ** 2 + cy[2] ** 2 + cy[3] ** 2) / 4
def analyse(t, x, y, p1, seed):
    ts = seed['t']; w0 = seed['E2'] - seed['E1']; po, pr_ = t >= ts, t < ts; p1f = p1[po][0]
    def win(m, pp):
        tt = t[m] - t[m][0]; nrm = np.sqrt(pp * (1 - pp))
        return tt, (x[m] - np.polyval(np.polyfit(tt, x[m], 1), tt)) / nrm, (y[m] - np.polyval(np.polyfit(tt, y[m], 1), tt)) / nrm
    A_ = win(po, p1[po]); B_ = win(pr_, p1f)
    ws = np.linspace(0.8 * w0, 1.2 * w0, 2001); Pa = np.array([fitw(*A_, w) for w in ws]); k = int(np.argmax(Pa)); wp = ws[k]
    return dict(w0=w0, wp=wp, d2=Pa[k] - fitw(*B_, wp), p1m=p1[po].mean())
R = {}
for ch, nm in RUNS:
    r = parse(nm)
    if r is None or r['seed'] is None or not r['r9']: print(f"  {ch}: brak"); continue
    t = np.array([row[0] for row in r['r9']]); res = []
    for k in range(K):
        x = np.array([row[2 + 3 * k] for row in r['r9']]); y = np.array([row[3 + 3 * k] for row in r['r9']]); p1 = np.array([row[4 + 3 * k] for row in r['r9']])
        res.append(analyse(t, x, y, p1, r['seed']))
    t8, x8, y8, p18, _ = r['r8'].T; R[ch] = dict(res=res, a8=analyse(t8, x8, y8, p18, r['seed']), C=r['C'])
Afun = lambda a, C: 4 * a['wp'] ** 3 * max(a['d2'], 0) / (3 * C ** 3)
tau = lambda A, C: (1 / A * AU_S * 1e9) * (CR / C) ** 3 if A > 0 else float('inf')
print("=== H969b: zarodek (0 st., 0,3) w P F=0 = analiza linii '# 968 RD' tego biegu (jak 968): w i |d12|^2 do 1e-6 wzgl. ===")
okb = False
if 'F0' in R:
    a, b = R['F0']['res'][kidx(0, 2)], R['F0']['a8']; okb = abs(a['wp'] / b['wp'] - 1) <= 1e-6 and abs(a['d2'] / b['d2'] - 1) <= 1e-6
    print(f"  w {a['wp']:.8f} / {b['wp']:.8f}, |d12|^2 {a['d2']:.6e} / {b['d2']:.6e}")
print(f"H969b: {'TAK' if okb else 'NIE'}")
print("=== per bieg i wielkosc: |d12|^2 po katach (0 ... 315 st.), srednia, (max - min) / srednia, <p1> ===")
AV = {}
for ch in R:
    for js, s0 in enumerate(S0S):
        v = [R[ch]['res'][kidx(ir, js)]['d2'] for ir in range(len(ROTS))]; m = float(np.mean(v)); AV[(ch, s0)] = m
        pm = np.mean([R[ch]['res'][kidx(ir, js)]['p1m'] for ir in range(len(ROTS))]); wv = [R[ch]['res'][kidx(ir, js)]['wp'] / R[ch]['res'][kidx(ir, js)]['w0'] for ir in range(len(ROTS))]
        print(f"  {ch:3s} s0 {s0:4.2f}: " + ' '.join(f"{x:.4f}" for x in v) + f" | srednia {m:.4f} | rozrzut {(max(v) - min(v)) / m:.3f} | <p1> {pm:.2e} | w / (E2 - E1) {min(wv):.5f} - {max(wv):.5f}")
okz = {ch: AV.get((ch, 0.03)) is not None and 0.95 <= AV[(ch, 0.03)] / AV[(ch, 0.1)] <= 1.05 for ch in ('F0', 'F1', 'pPs', 'oPs')}
print("=== H969z: <|d12|^2>(0,03) / <|d12|^2>(0,1) w [0,95; 1,05] (2p) ===")
print('  ' + ', '.join(f"{c} {AV[(c, 0.03)] / AV[(c, 0.1)]:.4f}" for c in okz if (c, 0.03) in AV))
print(f"H969z: " + ', '.join(f"{c} {'T' if okz[c] else 'N'}" for c in okz) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
print("=== H969c (GLOWNA C): przy 0,03, srednia po katach: p-Ps / o-Ps i F=1 / F=0 w [0,9; 1,1] ===")
rp = AV[('pPs', 0.03)] / AV[('oPs', 0.03)] if ('pPs', 0.03) in AV and ('oPs', 0.03) in AV else None
rh = AV[('F1', 0.03)] / AV[('F0', 0.03)] if ('F1', 0.03) in AV and ('F0', 0.03) in AV else None
okc = rp is not None and rh is not None and 0.9 <= rp <= 1.1 and 0.9 <= rh <= 1.1
print(f"  p-Ps / o-Ps {rp:.4f}, F=1 / F=0 {rh:.4f}" if rp and rh else "  brak"); print(f"H969c (GLOWNA C): {'TAK' if okc else 'NIE'}")
print("=== RAPORT: tau z <|d12|^2> (0,03, srednia po katach) ===")
for ch in R:
    a0 = R[ch]['res'][kidx(0, 0)]; A = 4 * a0['wp'] ** 3 * AV[(ch, 0.03)] / (3 * R[ch]['C'] ** 3); tt = tau(A, R[ch]['C'])
    q = QM[ch]; ref = 'Bickel i Goodman 1966: 1,600 ns' if ch in ('F0', 'F1') else ('QM 3,19 ns' if q[1] else 'QM: wzbronione')
    print(f"  {ch:3s}: |d12| {math.sqrt(AV[(ch, 0.03)]):.4f} (QM {q[0]}) | A {A:.4e} j.a. | tau {tt:.4f} ns ({ref})" + (f" | / 1,600 = {tt / 1.6:.4f}" if ch in ('F0', 'F1') else (f" | / 3,19 = {tt / 3.19:.4f}" if q[1] else '')))
if '2s' in R and 'F0' in R: print(f"  2s -> 1s / 2p (0,03, srednia po katach): {AV[('2s', 0.03)] / AV[('F0', 0.03)]:.4f}")
