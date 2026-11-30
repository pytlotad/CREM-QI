# Audit 891: elliptic lock energy offset -- verdicts H891g, k, h, e + report -> out/ana891.txt.
# Written after prereg891.txt and the launch, before any result.  Reference: 890 A (default kappa) from ../section-890/runs/runs890.tar.xz.
import os, glob, math, tarfile, tempfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
def load(p):
    hdr = {}; rows = []; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}
def summ(p, name):
    h, c = load(p); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); n = len(c['t']); k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean()
    Jrr = np.sqrt(mu * (c['rmin'] + c['rmax']) / 2)[k0:].mean(); Ek = c['E'][k0:].mean()
    return dict(name=name, mu=mu, n=round(h['N0']), e=h['E0'], kap=h['KAPPA'], Jk=Jp[k0:].mean(), sk=(c['J_tot'] - Jp)[k0:].mean(), Ek=Ek, Lk=c['L'][k0:].mean(),
                L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2), D=Ek + mu / (2 * Jt * Jt), Jrr=Jrr, Jt=Jt, dr=Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(), ncyc=n)
def ok_(p): return any(not l.startswith('#') and l.strip() for l in open(p))
R = {os.path.basename(p)[:-4]: summ(p, os.path.basename(p)[:-4]) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if ok_(p)}   # v2: skip runs stopped at t 0 (E8, RCUT)
tmp = tempfile.mkdtemp(); M890 = {'F0': 'A_H_F0', 'F1': 'A_H_F1', 'pPs': 'A_P_pPs', 'oPs': 'A_P_oPs'}
with tarfile.open(os.path.join(D, '..', 'section-890', 'runs', 'runs890.tar.xz')) as tf:
    for ch, b in M890.items():
        for t in ('e1', 'e2'): tf.extract(f'runs/{b}_{t}.txt', tmp); R[f'A890_{ch}_{t}'] = summ(os.path.join(tmp, 'runs', f'{b}_{t}.txt'), f'A890_{ch}_{t}')
pr("=== wszystkie biegi ===")
for k, r in sorted(R.items()):
    pr(f"  {k:14s} n {r['n']} e {r['e']:.4f} kappa {r['kap']:+.3e}  J_k - n {r['Jk'] - r['n']:+.3e} dryf {r['dr']:+.1e}  s_k {r['sk']:.4e}  L_k/L0 {r['Lk'] / r['L0']:.5f}"
       f"  E_k {r['Ek']:.10f}  D {r['D']:+.4e}  J_rr - J_tot {r['Jrr'] - r['Jt']:+.3e}  E_B(J_rr) - E_k {-r['mu'] / (2 * r['Jrr'] ** 2) - r['Ek']:+.3e}  cykle {r['ncyc']}")
CHS = ('F0', 'F1', 'pPs', 'oPs'); okg = okk = okh = oke = True
pr("=== reguly ===")
for ch in CHS:
    a, b = R[f'K0_{ch}_e1'], R[f'K0_{ch}_e2']; g = abs(a['D']) < 1e-8 and abs(b['D']) < 1e-8; okg &= g
    r5, r2, ref = R[f'K05_{ch}'], R[f'K20_{ch}'], R[f'A890_{ch}_e1']; q5, q2 = r5['D'] / ref['D'], r2['D'] / ref['D']
    gk = 0.45 <= q5 <= 0.55 and 1.8 <= q2 <= 2.2; okk &= gk
    kh = R[f'KH_{ch}']; gh = abs(kh['D'] - a['D']) < 1e-9; okh &= gh
    d3, d6 = R[f'E3_{ch}']['D'], ref['D']; d8 = R[f'E8_{ch}']['D'] if f'E8_{ch}' in R else float('nan'); ge = d3 < d6 < d8; oke &= ge
    pr(f"  {ch:4s}: K0 D e1 {a['D']:+.3e} e2 {b['D']:+.3e} {'T' if g else 'N'} | D/D890 K05 {q5:.4f} K20 {q2:.4f} {'T' if gk else 'N'}"
       f" | KH - K0 {kh['D'] - a['D']:+.2e} {'T' if gh else 'N'} | D(e 0,3 / 0,6 / 0,8) {d3:+.3e} / {d6:+.3e} / {d8:+.3e} {'T' if ge else 'N'}")
pr(f"H891g (GLOWNA G, 8/8): {'TAK' if okg else 'NIE'}"); pr(f"H891k (8/8): {'TAK' if okk else 'NIE'}"); pr(f"H891h (4/4): {'TAK' if okh else 'NIE'}"); pr(f"H891e (4/4): {'TAK' if oke else 'NIE'}{'' if all(f'E8_{c}' in R for c in CHS) else ' (E8 brak danych: STOP przy t 0, peryapsis < RCUT)'}")
for ch in CHS:
    if f'E8R_{ch}' in R: pr(f"  POST HOC E8R {ch} (RCUT 0,15 / 0,3): D {R[f'E8R_{ch}']['D']:+.4e}  (e 0,3 / 0,6: {R[f'E3_{ch}']['D']:+.3e} / {R[f'A890_{ch}_e1']['D']:+.3e})")
