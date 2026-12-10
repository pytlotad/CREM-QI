# Audit 968: rules H968b, f, s, t + report (pre-registered in prereg968.txt).  Written after the prereg, during the runs.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; HA_EV = 27.211386245988; HA_HZ = 6.579683920502e15
QM = {'H': (0.745, 1.595), 'P': (1.49, 3.19)}; MEAS = 1.600
RUNS = [('P', 'F0', 'P_P_F_H_F0_n2_L3_q10_k10'), ('P', 'F1', 'P_P_F_H_F1_n2_L3_q10_k10'), ('P', 'pPs', 'P_P_P_P_pPs_n2_L3_q10_k10'), ('P', 'oPs', 'P_P_P_P_oPs_n2_L3_q10_k10'),
        ('A', 'F0', 'A_P_F_H_F0_n2_L3_q10_k10'), ('L', 'F0', 'L_P_F_H_F0_n2_L1_q10_k40')]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    rd = []; seed = None; C = None; stop = None
    for l in open(p):
        if l.startswith('# 968 RD'): rd.append([float(x) for x in l.split()[3:8]])
        elif l.startswith('# 968 SEED'): t = l.split(); seed = dict(t=float(t[4]), E1=float(t[6]), E2=float(t[8]))
        elif l.startswith('# 871 '): t = l.split(); C = float(t[t.index('C') + 1])
        elif l.startswith('# STOP'): stop = l.strip()
    return dict(rd=np.array(rd), seed=seed, C=C, stop=stop)
def fitw(tt, xx, yy, w):
    M = np.c_[np.ones_like(tt), tt, np.cos(w * tt), np.sin(w * tt)]
    cx = np.linalg.lstsq(M, xx, rcond=None)[0]; cy = np.linalg.lstsq(M, yy, rcond=None)[0]
    return (cx[2] ** 2 + cx[3] ** 2 + cy[2] ** 2 + cy[3] ** 2) / 4
def analyse(r):
    t, x, y, p1, E = r['rd'].T; ts = r['seed']['t']; w0 = r['seed']['E2'] - r['seed']['E1']
    po, pr_ = t >= ts, t < ts; p1f = p1[po][0]
    def win(m, pp):
        tt = t[m] - t[m][0]; nrm = np.sqrt(pp * (1 - pp))
        xx = (x[m] - np.polyval(np.polyfit(tt, x[m], 1), tt)) / nrm; yy = (y[m] - np.polyval(np.polyfit(tt, y[m], 1), tt)) / nrm
        return tt, xx, yy
    A_ = win(po, p1[po]); B_ = win(pr_, p1f)
    ws = np.linspace(0.8 * w0, 1.2 * w0, 2001); Pa = np.array([fitw(*A_, w) for w in ws]); k = int(np.argmax(Pa)); wp = ws[k]
    half = Pa[k] / 2; lo = k; hi = k
    while lo > 0 and Pa[lo] > half: lo -= 1
    while hi < len(ws) - 1 and Pa[hi] > half: hi += 1
    ctrl = fitw(*B_, wp); d2 = Pa[k] - ctrl
    return dict(w0=w0, wp=wp, P=Pa[k], ctrl=ctrl, d2=d2, fwhm=(ws[hi] - ws[lo]) / wp, p1m=p1[po].mean(), edge=(k in (0, len(ws) - 1)))
R = {}
print("=== H968b: kontrola programu (test przed biegami: RAD 0 = local965 bajtowo; RAD 1 bez linii '# 968' = RAD 0) -- TAK (UZUPELNIENIE) ===")
print("=== per bieg: czestosc piku po zarodku wobec (E2 - E1)_model, moc (|d12|^2) po / kontrola, szerokosc, |d12|, A, tau ===")
for arm, ch, nm in RUNS:
    r = parse(nm)
    if r is None or r['seed'] is None or len(r['rd']) == 0: print(f"  {arm} {ch}: brak {'' if r is None else r['stop']}"); continue
    a = analyse(r); sp = 'H' if ch in ('F0', 'F1') else 'P'; C = r['C']
    A = 4 * a['wp'] ** 3 * max(a['d2'], 0) / (3 * C ** 3); tau = (1 / A * AU_S * 1e9) if A > 0 else float('inf'); taur = tau * (CR / C) ** 3
    a.update(A=A, tau=tau, taur=taur, sp=sp); R[(arm, ch)] = a
    ev = a['wp'] * HA_EV
    print(f"  {arm} {ch:3s}: w {a['wp']:.6f} / (E2 - E1) {a['w0']:.6f} = {a['wp'] / a['w0']:.5f}{' (brzeg siatki)' if a['edge'] else ''} | linia {ev:.5f} eV = {1239.84198 / ev:.4f} nm = {a['wp'] * HA_HZ:.5e} Hz"
          f" | |d12|^2 po {a['P']:.4e} kontrola {a['ctrl']:.4e} (x{a['P'] / max(a['ctrl'], 1e-300):.1f}) | FWHM / w {a['fwhm']:.2e} | <p1> {a['p1m']:.3e}"
          f" | |d12| {math.sqrt(max(a['d2'], 0)):.4f} (QM {QM[sp][0]}) | A {A:.4e} j.a. | tau {tau:.4f} ns (c rzeczywiste {taur:.4f}; QM {QM[sp][1]})")
okf = {}
for ch in ('F0', 'F1', 'pPs', 'oPs'):
    a = R.get(('P', ch)); okf[ch] = a is not None and 0.99 <= a['wp'] / a['w0'] <= 1.01 and a['P'] > 10 * a['ctrl'] and a['fwhm'] < 1e-2 and not a['edge']
print("=== H968f (bramka iii): w / (E2 - E1) w [0,99; 1,01], moc > 10 x kontrola, FWHM / w < 1e-2 ===")
print(f"H968f: " + ', '.join(f"{c} {'T' if okf[c] else 'N'}" for c in okf) + f" -> {'TAK' if all(okf.values()) else 'NIE'}")
a3, a1 = R.get(('P', 'F0')), R.get(('A', 'F0'))
oks = a3 is not None and a1 is not None and a3['A'] > 0 and 0.8 <= a1['A'] / a3['A'] <= 1.25
print("=== H968s: wodor F=0 A(RADS0 1,0) / A(RADS0 0,3) w [0,8; 1,25] ===")
print(f"  stosunek {a1['A'] / a3['A']:.4f}" if (a3 and a1 and a3['A'] > 0) else "  brak"); print(f"H968s: {'TAK' if oks else 'NIE'}")
okt = {ch: R.get(('P', ch)) is not None and 10 ** -0.5 <= R[('P', ch)]['taur'] / MEAS <= 10 ** 0.5 for ch in ('F0', 'F1')}
print("=== H968t (GLOWNA T): wodor tau / 1,600 ns (Bickel i Goodman 1966) w [0,316; 3,16] ===")
for ch in okt:
    a = R.get(('P', ch))
    if a: print(f"  {ch}: tau {a['taur']:.4f} ns / 1,600 = {a['taur'] / MEAS:.4f}")
print(f"H968t (GLOWNA T): " + ', '.join(f"{c} {'T' if okt[c] else 'N'}" for c in okt) + f" -> {'TAK' if all(okt.values()) else 'NIE'}")
print("=== RAPORT: Ps tau wobec 3,19 ns (QM, nie pomiar); 2s -> 1s (Delta l = 0) wobec 2p ===")
for ch in ('pPs', 'oPs'):
    a = R.get(('P', ch))
    if a: print(f"  {ch}: tau {a['taur']:.4f} ns / 3,19 = {a['taur'] / 3.19:.4f}")
aL = R.get(('L', 'F0'))
if aL and a3: print(f"  2s -> 1s: A {aL['A']:.4e} j.a. = {aL['A'] / a3['A']:.4f} x A(2p) | tau {aL['taur']:.4f} ns")
