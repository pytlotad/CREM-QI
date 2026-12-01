# Audit 902: rules H902e, x, p, n, h (pre-registered in prereg902.txt); H902b checked before the runs (recorded in UZUPELNIENIE).
import glob, os, numpy as np
HA_MEV = 27.211386245988e3
def load(p):
    E0 = None; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 902 WDG'): E0 = float(ln.split()[-1])
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return E0, {c: q[:, i] for i, c in enumerate(cols)}, stop
R = {}
for p in sorted(glob.glob('out/runs/*.txt')):
    nm = os.path.basename(p)[:-4]; E0, c, st = load(p); tok = nm.split('_'); n = int(tok[3][1:])
    dE = c['E12'] - E0; W = c['Wps'] + c['Wch']; res = dE - W
    R[nm] = dict(arm=tok[0], sp=tok[1], ch=tok[2], n=n, E0=E0, c=c, st=st, dE=dE, res=res, dEk=dE[-1], Wp=c['Wps'][-1], Wc=c['Wch'][-1],
                 rmax=np.max(np.abs(res)), dmax=np.max(np.abs(dE)), rel=dE[-1] / abs(E0), L0=c['L'][0], Lk=c['L'][-1], Jk=c['J_tot'][-1] - n, Jr=c['Jr'][-1])
def pr(*a): print(*a)
pr(f"=== wszystkie biegi ({len(R)}) ===")
for nm, r in R.items():
    pr(f"  {nm:16s} dE {r['dEk']:+.6e} ({r['rel']:+.3e} |E0|, {r['dEk'] * HA_MEV:+.4f} meV) W_psi {r['Wp']:+.6e} W_chi {r['Wc']:+.3e} max|R| {r['rmax']:.2e}"
       f" | L {r['L0']:.4f} -> {r['Lk']:.4f} J-n {r['Jk']:+.2e} J_r {r['Jr']:.4f} {r['st'] or ''}")
pr("=== H902e: bilans max|R| <= 0,02 max|dE| + 1e-9 (wszystkie) ===")
oke = True
for nm, r in R.items():
    g = r['rmax'] <= 0.02 * r['dmax'] + 1e-9; oke &= g
    if not g: pr(f"  ZLE {nm}: max|R| {r['rmax']:.2e}, max|dE| {r['dmax']:.2e}")
pr(f"  max |R| {max(r['rmax'] for r in R.values()):.2e} Ha");  pr(f"H902e: {'TAK' if oke else 'NIE'}")
pr("=== H902x (GLOWNA X): D, biegi ze skokiem (|dE| / |E0| >= 1e-5): |W_chi| <= 0,01 |dE| i |W_psi - dE| <= 0,02 |dE| ===")
okx = True; nsk = 0
for sp in ('H', 'P'):
    for ch in (('Z', 'F0', 'F1') if sp == 'H' else ('Z', 'pPs', 'oPs')):
        for nm, r in R.items():
            if r['arm'] != 'D' or r['sp'] != sp or r['ch'] != ch: continue
            if abs(r['rel']) < 1e-5: pr(f"  {sp} {ch:3s} {nm}: bez skoku ({r['rel']:+.2e}), poza regula"); continue
            nsk += 1; a = abs(r['Wc']) / abs(r['dEk']); b = abs(r['Wp'] - r['dEk']) / abs(r['dEk']); g = a <= 0.01 and b <= 0.02; okx &= g
            pr(f"  {sp} {ch:3s} {nm}: |W_chi|/|dE| {a:.2e}, |W_psi - dE|/|dE| {b:.2e} {'T' if g else 'N'}")
okx &= nsk > 0; pr(f"H902x (biegi ze skokiem {nsk}): {'TAK' if okx else 'NIE'}")
pr("=== H902p: P (bez psi) |dE| / |E0| < 1e-6 w 4 / 4; raport |L_kon - L0| ===")
P = [r for r in R.values() if r['arm'] == 'P']; okp = len(P) == 4 and all(abs(r['rel']) < 1e-6 and not r['st'] for r in P)
for nm, r in R.items():
    if r['arm'] == 'P': pr(f"  {nm}: dE/|E0| {r['rel']:+.2e}, |L_kon - L0| {abs(r['Lk'] - r['L0']):.4f}, J - n {r['Jk']:+.2e} {r['st'] or ''}")
pr(f"H902p: {'TAK' if okp else 'NIE'}")
pr("=== H902n: N (bez chi) |dE| / |E0| < 1e-5 w 4 / 4 ===")
N = [r for r in R.values() if r['arm'] == 'N']; okn = len(N) == 4 and all(abs(r['rel']) < 1e-5 and not r['st'] for r in N)
for nm, r in R.items():
    if r['arm'] == 'N': pr(f"  {nm}: dE/|E0| {r['rel']:+.2e}, L {r['L0']:.4f} -> {r['Lk']:.4f} {r['st'] or ''}")
pr(f"H902n: {'TAK' if okn else 'NIE'}")
pr("=== H902h: krok H 0,0025 wobec 0,005 ===")
okh = True
for sp in ('H', 'P'):
    a = R.get(f"H_{sp}_Z_n1_e8"); b = R.get(f"D_{sp}_Z_n1_e8")
    if not a or not b: okh = False; pr(f"  {sp}: brak"); continue
    d = abs(a['dEk'] / b['dEk'] - 1); g = d <= 0.01 and a['rmax'] <= 0.02 * a['dmax'] + 1e-9 and b['rmax'] <= 0.02 * b['dmax'] + 1e-9; okh &= g
    pr(f"  {sp}: dE(0,0025) {a['dEk']:+.6e}, dE(0,005) {b['dEk']:+.6e}, |iloraz - 1| {d:.2e} {'T' if g else 'N'}")
pr(f"H902h: {'TAK' if okh else 'NIE'}")
pr("=== RAPORT: przebieg (co 10 % cykli): t, dE / |E0|, W_psi / |E0|, W_chi / |E0|, L ===")
for nm, r in R.items():
    if r['arm'] not in ('D', 'Q') or r['ch'] != 'Z': continue
    c = r['c']; N_ = len(c['k']); pr(f"  {nm}:")
    for i in [min(N_ - 1, int(f * N_)) for f in (0, .02, .05, .1, .2, .3, .5, .7, 1.0)]:
        pr(f"    t {c['t'][i]:8.0f} dE {r['dE'][i] / abs(r['E0']):+.3e} Wpsi {c['Wps'][i] / abs(r['E0']):+.3e} Wchi {c['Wch'][i] / abs(r['E0']):+.1e} L {c['L'][i]:.4f} Jr {c['Jr'][i]:.4f}")
pr("=== RAPORT: nachylenie dE / dL (regresja po cyklach, pierwsze 30 % czasu -- wychwyt) ===")
for nm, r in R.items():
    if r['arm'] not in ('D', 'Q'): continue
    c = r['c']; m = c['t'] <= 0.3 * c['t'][-1]; x = c['L'][m] - c['L'][0]; y = r['dE'][m]
    if np.ptp(x) < 1e-3: pr(f"  {nm}: L nie przesuniete ({np.ptp(x):.1e})"); continue
    b, a0 = np.polyfit(x, y, 1); rr = np.corrcoef(x, y)[0, 1]
    pr(f"  {nm}: dE/dL {b:+.4e} Ha (wzgl. {b / abs(r['E0']):+.3e} |E0|), korelacja {rr:+.3f}")
