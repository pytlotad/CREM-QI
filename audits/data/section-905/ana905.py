# Audit 905: rules H905b, k, l, j, p (pre-registered in prereg905.txt).
import glob, os, tarfile, numpy as np
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
SER = ('S_H_S1_n1_t30', 'S_P_S1_n1_t30', 'T_H_F0_n1_t0', 'T_P_oPs_n1_t0', 'F_H_F0_n1_t60', 'Z_H_Z_n1')
KS = ((1.0, 'k10'), (0.5, 'k05'), (0.25, 'k025'))
def parse(lines):
    hdr = None; rows = []; cols = None; stop = None
    for ln in lines:
        if ln.startswith('# 904'): t = ln.split(); hdr = {t[i]: float(t[i + 1]) for i in range(2, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def meas(h, c):
    t = c['t']; n = np.c_[c['nx'], c['ny'], c['nz']]; S1 = np.c_[c['S1x'], c['S1y'], c['S1z']]; S2 = np.c_[c['S2x'], c['S2y'], c['S2z']]
    J = c['Ln'][:, None] * n + S1 + S2; J0 = J[0]; nj = np.linalg.norm(J0); dJ = np.max(np.linalg.norm(J - J0, axis=1)) / nj
    u = J / np.linalg.norm(J, axis=1)[:, None]; ang = np.max(np.arccos(np.clip(u @ u[0], -1, 1))); dL = (c['Ln'][0] - c['Ln'][-1]) / c['Ln'][0]
    jh = J.mean(0); jh /= np.linalg.norm(jh); b1 = np.cross(jh, [0, 1, 0]); b1 /= np.linalg.norm(b1); b2 = np.cross(jh, b1)
    def rate(X):
        if np.max(np.linalg.norm(X - (X @ jh)[:, None] * jh, axis=1)) < 1e-12: return float('nan')
        return np.polyfit(t, np.unwrap(np.arctan2(X @ b2, X @ b1)), 1)[0]
    return dict(dJ=dJ, dL=dL, ang=ang, On=rate(n), OS=rate(S2), J0=nj)
def pr(*a): print(*a)
pr("=== H905b: k 1 = 904 bajtowo ===")
okb = True; tf = tarfile.open('../section-904/runs/runs904.tar.xz')
for s in SER:
    a = tf.extractfile(f"runs/{s}.txt").read(); b = open(f"out/runs/{s}_k10.txt", 'rb').read(); g = a == b; okb &= g; pr(f"  {s}: {'IDENT' if g else 'ROZNE'}")
pr(f"H905b: {'TAK' if okb else 'NIE'}")
R = {}
for s in SER:
    for k, kt in KS:
        h, c, st = parse(open(f"out/runs/{s}_{kt}.txt")); R[(s, k)] = dict(h=h, c=c, st=st, **(meas(h, c) if not st else {}))
pr("=== wszystkie biegi ===")
for (s, k), r in R.items():
    if r['st']: pr(f"  {s} k {k}: {r['st']}"); continue
    pr(f"  {s:16s} k {k:4.2f}: dJ {r['dJ']:.3e} (dJ / k {r['dJ'] / k:.3e}), dL {r['dL']:+.3e}, kat J {r['ang']:.2e} rad, Omega_S {r['OS']:.6e}, Omega_n {r['On']:.6e}")
pr("=== H905k (GLOWNA K): dJ = a + b k, b > 0 i |a| <= 0,1 dJ(1);  H905l: to samo dla dL ===")
okk = okl = True
for s in SER:
    rs = [R[(s, k)] for k, _ in KS]
    if any(r['st'] for r in rs): okk = okl = False; pr(f"  {s}: STOP"); continue
    ks = np.array([k for k, _ in KS])
    b, a = np.polyfit(ks, [r['dJ'] for r in rs], 1); g = b > 0 and abs(a) <= 0.1 * rs[0]['dJ']; okk &= g
    bl, al = np.polyfit(ks, [r['dL'] for r in rs], 1); gl = bl > 0 and abs(al) <= 0.1 * rs[0]['dL']; okl &= gl
    pr(f"  {s:16s}: dJ {rs[0]['dJ']:.3e} / {rs[1]['dJ']:.3e} / {rs[2]['dJ']:.3e}, a {a:+.2e} (a / dJ(1) {a / rs[0]['dJ']:+.3f}), b {b:+.3e} {'T' if g else 'N'} |"
       f" dL {rs[0]['dL']:+.3e} / {rs[1]['dL']:+.3e} / {rs[2]['dL']:+.3e}, a {al:+.2e} ({al / rs[0]['dL']:+.3f}) {'T' if gl else 'N'} | kat J {rs[0]['ang']:.1e} / {rs[1]['ang']:.1e} / {rs[2]['ang']:.1e}")
pr(f"H905k: {'TAK' if okk else 'NIE'}"); pr(f"H905l: {'TAK' if okl else 'NIE'}")
pr("=== H905j: k 0,25 dJ <= 1e-3 ===")
okj = all((not R[(s, 0.25)]['st']) and R[(s, 0.25)]['dJ'] <= 1e-3 for s in SER)
pr("  " + ", ".join(f"{s} {R[(s, 0.25)].get('dJ', float('nan')):.2e}" for s in SER)); pr(f"H905j: {'TAK' if okj else 'NIE'}")
pr("=== H905p: S_H, S_P przy k 0,25 |Omega / Omega_A - 1| <= 0,01 (S i n), odchylka k 0,25 < k 1 ===")
okp = True
for s, sp in (('S_H_S1_n1_t30', 'H'), ('S_P_S1_n1_t30', 'P')):
    dv = {}
    for k, _ in KS:
        r = R[(s, k)]; OA = r['h']['k2'] * MU[sp] ** 3 / 0.8 ** 3 * r['J0']; dv[k] = (r['OS'] / OA - 1, r['On'] / OA - 1)
    g = max(abs(x) for x in dv[0.25]) <= 0.01 and max(abs(x) for x in dv[0.25]) < max(abs(x) for x in dv[1.0]); okp &= g
    pr(f"  {s}: odchylka S / n: k 1 {dv[1.0][0]:+.2e} / {dv[1.0][1]:+.2e}, k 0,5 {dv[0.5][0]:+.2e} / {dv[0.5][1]:+.2e}, k 0,25 {dv[0.25][0]:+.2e} / {dv[0.25][1]:+.2e} {'T' if g else 'N'}")
pr(f"H905p: {'TAK' if okp else 'NIE'}")
