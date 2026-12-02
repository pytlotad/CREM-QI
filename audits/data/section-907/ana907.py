# Audit 907: rules H907b, w, m, s, a, t, d + Ps report + lines (pre-registered in prereg907.txt).  Definitions as ../section-906/ana906.py.
import os, glob, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
WV = {'W20': 2.0, 'W10': 1.0, 'W05': 0.5}; KV = {'k05': 0.5, 'k10': 1.0, 'k20': 2.0}; KS = ('k05', 'k10', 'k20')
def load(lines):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in lines:
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def dphiS(C, L): al = 1 / C; return 2 * math.pi * (L / math.sqrt(L * L - al * al) - 1)
def meas(nm, lines, n, Li, k):
    h, c, st = load(lines); n_ = len(c['t']); r = dict(name=nm, n=n, Li=Li, k=k, st=st, ncyc=n_)
    if n_ >= 10:
        M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_)
        Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Lk = c['L'][k0:].mean()
        r.update(mu=mu, M=M, C=h['C'], Jt=Jt, Jk=Jp[k0:].mean(), Lk=Lk, Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, Lk), dph=c['dtheta-2pi'][k0:].mean(),
                 dS=dphiS(h['C'], Lk), dr=Jp[int(0.9 * n_):].mean() - Jp[int(0.7 * n_):k0].mean(), tend=c['t'][-1])
    return r
def good(r): return 'dr' in r and not r['st'] and abs(r['dr']) < 1e-6 and abs(r['Lk'] / r['Li'] - 1) <= 1e-3
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; arm, sp, ch, ns, ls, wt, kt = nm.split('_')
    R[(arm, sp, ch, int(ns[1:]), int(ls[1:]), wt, kt)] = meas(nm, open(p), int(ns[1:]), int(ls[1:]) / 2, KV[kt])
# 906 reference (W 2.0) for hydrogen n 1, 2 L 1/2 and (2, 3/2), from archive
tf = tarfile.open(os.path.join(D, '..', 'section-906', 'runs', 'runs906.tar.xz'))
for ch in ('Z', 'F0', 'F1'):
    for n, l2 in ((1, 1), (2, 1), (2, 3)):
        for kt in KS:
            nm = f"H_{ch}_n{n}_L{l2}_{kt}"; R[('W', 'H', ch, n, l2, 'W20', kt)] = meas('906:' + nm, tf.extractfile(f"runs/{nm}.txt").read().decode().splitlines(True), n, l2 / 2, KV[kt])
pr(f"=== wszystkie biegi ({len(R)}, w tym 27 z 906 przy W 2,0) ===")
for key in sorted(R):
    r = R[key]
    if 'Ek' not in r: pr(f"  {r['name']:26s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:26s} J_tot-n {r['Jt'] - r['n']:+.3e} J_phi-n {r['Jk'] - r['n']:+.3e} dryf {r['dr']:+.1e} L_k/L_imp {r['Lk'] / r['Li']:.6f} E_k {r['Ek']:.11f} D {r['D']:+.5e}"
       f" R_ref {r['Rr']:+.5e} dphi {r['dph']:.5e} dphi_S {r['dS']:.5e} t_k {r['tend']:.0f} {'DOBRY' if good(r) else ''} {r['st'] or ''}")
pr("=== H907b: B = 906 bajtowo ===")
okb = tf.extractfile('runs/H_Z_n1_L1_k10.txt').read() == open(os.path.join(O, 'B_H_Z_n1_L1_W20_k10.txt'), 'rb').read()
pr(f"H907b: {'TAK' if okb else 'NIE'}")
def series(arm, sp, ch, n, l2, wt):
    rs = [R.get((arm, sp, ch, n, l2, wt, kt)) for kt in KS]
    if any(r is None or 'Ek' not in r or r['st'] for r in rs): return None
    x = np.array([r['k'] for r in rs]); b, R0 = np.polyfit(x, [r['D'] for r in rs], 1); be, E0 = np.polyfit(x, [r['Ek'] for r in rs], 1); bp, P0 = np.polyfit(x, [r['dph'] for r in rs], 1)
    Rr = np.mean([r['Rr'] for r in rs]); dS = np.mean([r['dS'] for r in rs])
    return dict(rs=rs, R0=R0, E0=E0, P0=P0, Rr=Rr, dS=dS, good=all(good(r) for r in rs), gs=abs(R0 - Rr) <= 0.01 * abs(Rr), ga=P0 > 0 and abs(P0 / dS - 1) <= 0.01)
def show(lab, f):
    if f is None: pr(f"  {lab}: brak / STOP"); return
    pr(f"  {lab}: dobra {'T' if f['good'] else 'N'} (dryf {' / '.join('%+.1e' % r['dr'] for r in f['rs'])}; L_k/L_imp {' / '.join('%.5f' % (r['Lk'] / r['Li']) for r in f['rs'])})"
       f" | R0/R_ref {f['R0'] / f['Rr']:.5f} {'T' if f['gs'] else 'N'} | dphi0/dphi_S {f['P0'] / f['dS']:.5f} {'T' if f['ga'] else 'N'} | E0 {f['E0']:.11f}")
HCH = ('Z', 'F0', 'F1'); S12 = ((1, 1), (2, 1))
pr("=== H907w (GLOWNA W): serie L 1/2 n 1, 2 wodoru dobre przy W 1,0 lub 0,5 ===")
FW = {}; okW = {}
for wt in ('W20', 'W10', 'W05'):
    pr(f" W {WV[wt]}:" + ('  (906)' if wt == 'W20' else ''))
    for ch in HCH:
        for n, l2 in S12: f = series('W', 'H', ch, n, l2, wt); FW[(ch, n, l2, wt)] = f; show(f"{ch:2s} ({n}, {l2}/2)", f)
    okW[wt] = all(FW[(ch, n, l2, wt)] is not None and FW[(ch, n, l2, wt)]['good'] for ch in HCH for n, l2 in S12)
    pr(f"  wszystkie 6 dobre: {'TAK' if okW[wt] else 'NIE'}")
okw = okW['W10'] or okW['W05']; pr(f"H907w: {'TAK' if okw else 'NIE'}")
pr("=== H907m: max |dryf| po 18 biegach L 1/2 n 1, 2 maleje W 2,0 -> 1,0 -> 0,5 ===")
mx = {wt: max(abs(R[('W', 'H', ch, n, l2, wt, kt)].get('dr', float('inf'))) for ch in HCH for n, l2 in S12 for kt in KS) for wt in ('W20', 'W10', 'W05')}
okm = mx['W20'] > mx['W10'] > mx['W05']; pr("  " + ", ".join(f"W {WV[w]} {mx[w]:.2e}" for w in mx)); pr(f"H907m: {'TAK' if okm else 'NIE'}")
WS = 'W10' if okW['W10'] else 'W05'
pr(f"=== H907s (GLOWNA S), H907a (GLOWNA A): przy W {WV[WS]} ===")
oks = all(FW[(ch, n, l2, WS)] is not None and FW[(ch, n, l2, WS)]['gs'] for ch in HCH for n, l2 in S12)
oka = all(FW[(ch, n, l2, WS)] is not None and FW[(ch, n, l2, WS)]['ga'] for ch in HCH for n, l2 in S12)
for ch in HCH:
    for n, l2 in S12: show(f"{ch:2s} ({n}, {l2}/2) W {WV[WS]}", FW[(ch, n, l2, WS)])
pr(f"H907s: {'TAK' if oks else 'NIE'}"); pr(f"H907a: {'TAK' if oka else 'NIE'}")
pr("=== H907t: Z (3, 1/2), (3, 3/2), TEND 1,2e5, W 2,0 / 0,5 ===")
okt = True
for n, l2 in ((3, 1), (3, 3)):
    any_ok = False
    for wt in ('W20', 'W05'):
        f = series('T', 'H', 'Z', n, l2, wt); show(f"Z ({n}, {l2}/2) W {WV[wt]}", f)
        if f is not None and f['good'] and f['gs'] and f['ga']: any_ok = True
    okt &= any_ok
pr(f"H907t: {'TAK' if okt else 'NIE'}")
pr("=== H907d: (2, 3/2) przy W 0,5 (porownawczo W 2,0 z 906) ===")
okd = True; FD = {}
for ch in HCH:
    show(f"{ch:2s} (2, 3/2) W 2.0 (906)", series('W', 'H', ch, 2, 3, 'W20'))
    f = series('D', 'H', ch, 2, 3, 'W05'); FD[ch] = f; show(f"{ch:2s} (2, 3/2) W 0.5", f); okd &= f is not None and f['good'] and f['gs'] and f['ga']
pr(f"H907d: {'TAK' if okd else 'NIE'}")
pr("=== Ps (raport) W 1,0 ===")
FP = {}
for ch in ('Z', 'pPs', 'oPs'):
    for n, l2 in S12: f = series('P', 'P', ch, n, l2, 'W10'); FP[(ch, n, l2)] = f; show(f"{ch:3s} ({n}, {l2}/2)", f)
pr("=== LINIE (E0 z ekstrapolacji kappa -> 0) ===")
def ln3(dE, ref=None):
    f = dE * HA_MHZ; s = f"{f:,.1f} MHz = {2.99792458e11 / f:.4f} nm = {dE * HA_EV:.6f} eV"
    if ref: dev = f - ref; s += f"; wobec pomiaru {dev:+,.1f} MHz = {dev / ref:+.2e} = {dev / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
    return s
for wt in ('W20', 'W10', 'W05'):
    fs = {}
    for ch in HCH:
        a, b = FW[(ch, 1, 1, wt)], FW[(ch, 2, 1, wt)]
        if a is None or b is None: continue
        fs[ch] = (b['E0'] - a['E0']) * HA_MHZ
        pr(f"  wodor W {WV[wt]} {ch:2s} (1, 1/2) -> (2, 1/2): {ln3(b['E0'] - a['E0'], REF['H'])}  [serie dobre: {'T' if a['good'] and b['good'] else 'N'}]")
    if 'F0' in fs and 'F1' in fs: d = fs['F1'] - fs['F0']; pr(f"  wodor W {WV[wt]} F=1 - F=0: {d:+.1f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.3f} ueV (pomiar -1242,85 MHz)")
for ch in HCH:
    a, b = FW[(ch, 2, 1, 'W05')], FD[ch]
    if a is None or b is None: continue
    dE = b['E0'] - a['E0']; pr(f"  wodor W 0.5 {ch:2s} (2, 3/2) - (2, 1/2): {dE * HA_MHZ:+,.2f} MHz = {dE * HA_EV * 1e6:+.3f} ueV = {dE * HA_EV:+.4e} eV"
                               f"  [serie dobre: {'T' if a['good'] and b['good'] else 'N'}] (porownawczo 2P3/2 - 2P1/2 = 10 969,045 MHz = +45,36 ueV, Hagley i Pipkin 1994)")
fs = {}
for ch in ('Z', 'pPs', 'oPs'):
    a, b = FP[(ch, 1, 1)], FP[(ch, 2, 1)]
    if a is None or b is None: continue
    fs[ch] = (b['E0'] - a['E0']) * HA_MHZ; pr(f"  Ps W 1.0 {ch:3s} (1, 1/2) -> (2, 1/2): {ln3(b['E0'] - a['E0'], REF['P'])}  [serie dobre: {'T' if a['good'] and b['good'] else 'N'}]")
if 'pPs' in fs and 'oPs' in fs: d = fs['oPs'] - fs['pPs']; pr(f"  Ps o-Ps - p-Ps: {d:+.1f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.3f} ueV")
