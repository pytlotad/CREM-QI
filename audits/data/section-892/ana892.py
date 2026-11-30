# Audit 892: MODE 1 elliptic locks, kappa -> 0 extrapolation -- verdicts H892l, s, p, q, b + report -> out/ana892.txt.
# Written after prereg892.txt and the launch, before any result.  Archive: 890 B (hydrogen n = 2 ellipse k 1, circular n = 1) from runs890.tar.xz.
import os, glob, math, tarfile, tempfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}
def summ(p, name):
    h, c = load(p); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); n = len(c['t']); k0 = int(0.8 * n)
    if n < 10: return None
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['E'][k0:].mean()
    return dict(name=name, h=h, mu=mu, C=h['C'], n=round(h['N0']), e=h['E0'], kap=h['KAPPA'], Jk=Jp[k0:].mean(), sk=(c['J_tot'] - Jp)[k0:].mean(), Jt=Jt, Ek=Ek,
                Lk=c['L'][k0:].mean(), L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2), D=Ek + mu / (2 * Jt * Jt), dr=Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(), tend=c['t'][-1])
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    r = summ(p, os.path.basename(p)[:-4])
    if r: R[r['name']] = r
tmp = tempfile.mkdtemp()
with tarfile.open(os.path.join(D, '..', 'section-890', 'runs', 'runs890.tar.xz')) as tf:
    for ch in ('Z', 'F0', 'F1'):
        for t in ('e2', 'c1'): tf.extract(f'runs/B_H_{ch}_{t}.txt', tmp)
        R[f'W2_{ch}_k10'] = summ(os.path.join(tmp, 'runs', f'B_H_{ch}_e2.txt'), f'W2_{ch}_k10(890)'); R[f'C1_{ch}'] = summ(os.path.join(tmp, 'runs', f'B_H_{ch}_c1.txt'), f'C1_{ch}(890)')
    for ch in ('Z', 'pPs', 'oPs'): tf.extract(f'runs/B_P_{ch}_c1.txt', tmp); R[f'C1P_{ch}'] = summ(os.path.join(tmp, 'runs', f'B_P_{ch}_c1.txt'), f'C1P_{ch}(890)')
def Erel(r, kind):
    mu, C = r['mu'], r['C']; a = 1 / C; J = r['Jt']; L = r['Lk']
    if r['e'] < 0.1: N = math.sqrt(J * J - a * a)
    elif kind == 'S': N = J - L + math.sqrt(L * L - a * a)
    else: N = J - a * a / math.sqrt(L * L - a * a)
    return mu * C * C * ((1 + a * a / (N * N)) ** -0.5 - 1) + mu / (2 * J * J)
pr("=== wszystkie biegi ===")
for k in sorted(R):
    r = R[k]; pr(f"  {r['name']:16s} n {r['n']} e {r['e']:.3f} kappa {r['kap']:+.3e}  J_k - n {r['Jk'] - r['n']:+.3e} dryf {r['dr']:+.1e}  s_k {r['sk']:.4e}  L_k/L0 {r['Lk'] / r['L0']:.5f}"
                 f"  E_k {r['Ek']:.10f}  D {r['D']:+.4e}  S {Erel(r, 'S'):+.4e}  P {Erel(r, 'P'):+.4e}  t_k {r['tend']:.0f}")
KS = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); okl = oks = okp = True; FIT = {}
pr("=== serie wodoru: ekstrapolacja kappa -> 0 ===")
for tag in ('W1', 'W2'):
    for ch in ('Z', 'F0', 'F1'):
        rs = [R[f'{tag}_{ch}_{kt}'] for kt, _ in KS]; x = np.array([k for _, k in KS]); y = np.array([r['D'] for r in rs]); ye = np.array([r['Ek'] for r in rs])
        b, R0 = np.polyfit(x, y, 1); res = np.max(np.abs(y - (R0 + b * x))); be, E0 = np.polyfit(x, ye, 1)
        RS = np.mean([Erel(r, 'S') for r in rs]); RP = np.mean([Erel(r, 'P') for r in rs])
        gl = res < 0.03 * abs(y[2] - y[0]); gs = abs(R0 - RS) < 0.05 * abs(RS); gp = abs(R0 - RP) < 0.05 * abs(RP); okl &= gl; oks &= gs; okp &= gp
        FIT[(tag, ch)] = dict(R0=R0, E0=E0, RS=RS, rs=rs)
        pr(f"  {tag} {ch:3s}: D(k) {y[0]:+.4e} / {y[1]:+.4e} / {y[2]:+.4e}  R0 {R0:+.4e} b {b:+.3e} reszta {res:.1e} {'T' if gl else 'N'}"
           f" | S {RS:+.4e} R0/S {R0 / RS:.4f} {'T' if gs else 'N'} | P {RP:+.4e} R0/P {R0 / RP:.4f} {'T' if gp else 'N'}  dryf {max(abs(r['dr']) for r in rs):.1e}")
pr(f"H892l (6): {'TAK' if okl else 'NIE'}"); pr(f"H892s (GLOWNA S, 6): {'TAK' if oks else 'NIE'}"); pr(f"H892p (6): {'TAK' if okp else 'NIE'}")
okq = True; LN = {}
pr("=== linia wodoru kolowa 1 (890 B) -> elipsa 2 (kappa -> 0) ===")
for ch in ('Z', 'F0', 'F1'):
    c1, f = R[f'C1_{ch}'], FIT[('W2', ch)]; rc1 = c1['D']; rel = (f['R0'] - rc1) * HA_MHZ; somm = (f['RS'] - Erel(c1, 'S')) * HA_MHZ
    g = abs(rel / somm - 1) < 0.05; okq &= g; e = f['E0'] - c1['Ek']; m = e * HA_MHZ; LN[ch] = m; ref = REF['H']; B = 3 * c1['mu'] / 8
    pr(f"  {ch:3s}: czesc relatywistyczna {rel:+,.1f} MHz (Sommerfeld {somm:+,.1f}; Dirac przy C 137 +30 111) {'T' if g else 'N'}"
       f" | linia {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV, wobec Bohra {(e - B) * HA_MHZ:+,.1f} MHz")
pr(f"  F=1 - F=0 {LN['F1'] - LN['F0']:+.1f} MHz (pomiar -1242,85)")
pr(f"H892q (3): {'TAK' if okq else 'NIE'}")
pr("=== Ps (raport; H892b) ===")
okb = True
for tag in ('P1', 'P2'):
    for ch in ('Z', 'pPs', 'oPs'):
        rs = [R.get(f'{tag}_{ch}_{kt}') for kt, _ in KS]
        if any(r is None for r in rs): okb = False; pr(f"  {tag} {ch}: brak danych"); continue
        locks = [abs(r['dr']) < 1e-6 for r in rs]; okb &= all(locks)
        x = np.array([k for _, k in KS]); y = np.array([r['D'] for r in rs]); b, R0 = np.polyfit(x, y, 1); be, E0 = np.polyfit(x, np.array([r['Ek'] for r in rs]), 1)
        pr(f"  {tag} {ch:3s}: blokady {''.join('T' if l else 'N' for l in locks)}  J_k - n {', '.join(f'{r['Jk'] - r['n']:+.2e}' for r in rs)}  D(k) {', '.join(f'{v:+.3e}' for v in y)}"
           f"  R0 {R0:+.4e}  S(czastka probna) {np.mean([Erel(r, 'S') for r in rs]):+.4e}  E0 {E0:.10f}")
        if tag == 'P2':
            c1 = R[f'C1P_{ch}']; e = E0 - c1['Ek']; m = e * HA_MHZ; ref = REF['P']
            pr(f"        linia kolowa 1 (890 B) -> elipsa 2: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
pr(f"H892b (18): {'TAK' if okb else 'NIE'}")
