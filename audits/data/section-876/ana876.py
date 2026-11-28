# Audit 876: field-density dipole R = |d_psi''|^2 / |r''|^2 vs paper R_p = b^2 / (b^2 + 4 pi^2), b = 2 Gamma T_w -> out/ana876.txt.
# Written after prereg876.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
GAM = 1e-3
def load(p):
    hdr = {}; cyc = []; dip = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'):
            t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# DIP'): dip.append([float(x) for x in ln.split()[2:]])
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): cyc.append([float(x) for x in ln.split()])
    return hdr, np.array(cyc), np.array(dip), stop
def fit(t, y, om):
    A = [np.ones_like(t)]
    for h in (1, 2, 3): A += [np.cos(h * om * t), np.sin(h * om * t)]
    c = np.linalg.lstsq(np.array(A).T, y, rcond=None)[0]; return [(c[2 * h - 1] ** 2 + c[2 * h] ** 2) for h in (1, 2, 3)]
def windows(hdr, cyc, dip):
    T0 = 2 * math.pi * hdr['N0'] ** 3 * (hdr['M1'] + hdr['M2']) / (hdr['M1'] * hdr['M2']); out = []
    if len(dip) == 0: return out
    br = np.where(np.diff(dip[:, 0]) > 2 * T0 / 64)[0]; parts = np.split(dip, br + 1)
    for w in parts:
        t0, t1 = w[0, 0], w[-1, 0]
        if t1 - t0 < 4 * T0: continue
        sel = (cyc[:, 1] >= t0) & (cyc[:, 1] <= t1); tc = cyc[sel, 1]
        if len(tc) < 3: continue
        Tw = float(np.median(np.diff(tc))); Jw = float(cyc[sel, 2].mean()); om = 2 * math.pi / Tw; t = w[:, 0]
        num = sum((h * om) ** 4 * (a + b) for h, a, b in zip((1, 2, 3), fit(t, w[:, 1], om), fit(t, w[:, 2], om)))
        den = sum((h * om) ** 4 * (a + b) for h, a, b in zip((1, 2, 3), fit(t, w[:, 3], om), fit(t, w[:, 4], om)))
        b = 2 * GAM * Tw; Rp = b * b / (b * b + 4 * math.pi ** 2)
        out.append(dict(t0=t0, Tw=Tw, Jw=Jw, R=num / den, Rp=Rp))
    return out
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]
    if nm.startswith('C') or nm.startswith('PH_'): continue   # PH_ = POST HOC (UZUPELNIENIE 1), outside the prereg set
    hdr, cyc, dip, stop = load(p); ws = windows(hdr, cyc, dip)
    n = round(hdr['N0']); main = [w for w in ws if abs(w['t0'] - 3e4) < 1e3]; w2 = [w for w in ws if abs(w['t0'] - 2e4) < 1e3]
    R[nm] = dict(g=nm[0], sp='H' if hdr['M1'] > 2 else 'Ps', n=n, stop=stop, ws=ws, m=main[0] if main else None, w2=w2[0] if w2 else None)
pr("=== biegi 876 (okna DIP: t0, T_w, J_w, R, R_p, R / R_p) ===")
for nm, r in R.items():
    pr(f"  {nm:10s} {r['sp']:2s} n {r['n']}{'  STOP' if r['stop'] else ''}")
    for w in r['ws']:
        pr(f"      okno t0 {w['t0']:8.0f}  T_w {w['Tw']:9.4f}  J_w {w['Jw']:.6f}  R {w['R']:.4e}  R_p {w['Rp']:.4e}  R/R_p {w['R'] / w['Rp']:.4f}  sqrt(R) {math.sqrt(w['R']):.3e}")
ok = lambda r: r['m'] is not None and not r['stop']
# H876c
lg = open(os.path.join(D, 'out', 'runs876.log')).read(); okc = 'C1 IDENT' in lg and 'C2 IDENT' in lg
pr(f"H876c (DIP=0 = 875, DIP=1 bez '# DIP' = DIP=0): {'TAK' if okc else 'NIE'}")
# H876l
okl = True
for ch in ('H_F0', 'H_F1', 'P_pPs', 'P_oPs'):
    sub = [r for k, r in R.items() if k.startswith('L_' + ch[0]) and k.endswith(ch[2:])]
    g = sum(ok(r) and abs(r['m']['Jw'] - r['n']) < 0.005 and r['m']['R'] < 1e-2 for r in sub)
    pr(f"  L {ch}: zablokowany i R < 1e-2 {g}/{len(sub)}"); okl &= g == 2
pr(f"H876l (GLOWNA): {'TAK' if okl else 'NIE'}")
# H876p
allr = [(k, r) for k, r in R.items() if ok(r)]; bad = [k for k, r in allr if not 0.5 <= r['m']['R'] / r['m']['Rp'] <= 2]
okp = not bad and len(allr) == len(R)
pr(f"H876p (R / R_p w [0,5; 2]: {len(allr) - len(bad)}/{len(R)} waznych; poza {bad}): {'TAK' if okp else 'NIE'}")
# H876u
gu = 0
for k, r in R.items():
    if r['g'] != 'U': continue
    lk = 'L' + k[1:]; l = R.get(lk)
    unl = ok(r) and abs(r['m']['Jw'] - round(r['m']['Jw'])) > 0.1
    q = (r['m']['R'] / r['m']['Rp']) / (l['m']['R'] / l['m']['Rp']) if unl and l and ok(l) else float('nan')
    g = unl and 0.5 <= q <= 2; gu += g
    pr(f"  {k} / {lk}: niezablokowany {'T' if unl else 'N'} (J_w {r['m']['Jw'] if r['m'] else float('nan'):.4f}), stosunek {q:.4f} {'T' if g else 'N'}")
pr(f"H876u ({gu}/8): {'TAK' if gu == 8 else 'NIE'}")
mx = max(math.sqrt(w['R']) for r in R.values() for w in r['ws'])
pr(f"H876x (sqrt(R) < 0,2 we wszystkich, max {mx:.3e}): {'TAK' if mx < 0.2 else 'NIE'}")
gs = 0
for k, r in R.items():
    if r['g'] != 'L': continue
    d = abs(r['w2']['R'] / r['m']['R'] - 1) if r['w2'] and r['m'] else float('nan'); g = d < 0.3; gs += g
    pr(f"  {k}: R(2e4) / R(3e4) - 1 = {d:+.3f} {'T' if g else 'N'}")
pr(f"H876s ({gs}/8): {'TAK' if gs == 8 else 'NIE'}")
