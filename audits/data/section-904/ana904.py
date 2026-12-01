# Audit 904: rules H904p, i, ii, j, f and report T (pre-registered in prereg904.txt); H904b checked before the runs (UZUPELNIENIE).
import glob, os, numpy as np
HA_EV = 27.211386245988; HA_MHZ = 6.579683920502e9
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
def load(p):
    hdr = None; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 904'): t = ln.split(); hdr = {t[i]: float(t[i + 1]) for i in range(2, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
R = {}
for p in sorted(glob.glob('out/runs/*.txt')):
    nm = os.path.basename(p)[:-4]; h, c, st = load(p); tok = nm.split('_')
    R[nm] = dict(arm=tok[0], sp=tok[1], ch=tok[2], n=int(tok[3][1:]), par=tok[4] if len(tok) > 4 else '', h=h, c=c, st=st)
def pr(*a): print(*a)
def prec(r):
    c = r['c']; t = c['t']; n = np.c_[c['nx'], c['ny'], c['nz']]; S1 = np.c_[c['S1x'], c['S1y'], c['S1z']]; S2 = np.c_[c['S2x'], c['S2y'], c['S2z']]
    J = c['Ln'][:, None] * n + S1 + S2; J0 = J[0]; dJ = np.max(np.linalg.norm(J - J0, axis=1)) / np.linalg.norm(J0)
    jh = J.mean(0); jh /= np.linalg.norm(jh); b1 = np.cross(jh, [0, 1, 0]); b1 /= np.linalg.norm(b1); b2 = np.cross(jh, b1)
    def rate(X):
        if np.max(np.linalg.norm(X - (X @ jh)[:, None] * jh, axis=1)) < 1e-12: return float('nan')
        return np.polyfit(t, np.unwrap(np.arctan2(X @ b2, X @ b1)), 1)[0]
    return dict(J0=np.linalg.norm(J0), dJ=dJ, On=rate(n), OS1=rate(S1), OS2=rate(S2), r3=c['r3m'].mean(), n=n, S1=S1, S2=S2)
pr(f"=== H904p (bramka iii'): D3 1 SOF 0 TILT 0 wobec D3 0, kolumny 1-13, max wzgledna roznica <= 1e-10 ===")
okp = True; NAMES = ['k', 't', 'J_tot', 'A', 'L', 'dtheta-2pi', 'E', 'Phi1', 'Phi2', 'rmin', 'rmax', 'Rread', 'amp']
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('Z', 'pPs', 'oPs'))):
    for ch in chs:
        a = R.get(f"P_{sp}_{ch}_n1_d0"); b = R.get(f"P_{sp}_{ch}_n1_d1")
        if not a or not b: okp = False; pr(f"  {sp} {ch}: brak"); continue
        m = min(len(a['c']['k']), len(b['c']['k'])); same = len(a['c']['k']) == len(b['c']['k'])
        d = max(np.max(np.abs(a['c'][k][:m] - b['c'][k][:m]) / (np.abs(a['c'][k][:m]) + 1e-300)) for k in NAMES)
        g = same and d <= 1e-10; okp &= g; pr(f"  {sp} {ch:3s}: cykle {len(a['c']['k'])} / {len(b['c']['k'])}, max wzgl. roznica {d:.2e} {'T' if g else 'N'}")
pr(f"H904p: {'TAK' if okp else 'NIE'}")
pr("=== H904i (bramka i): bez spinu |n - z| <= 1e-6 na obieg i na koncu ===")
oki = True
for nm, r in R.items():
    if r['arm'] != 'Z': continue
    c = r['c']; dev = np.sqrt(c['nx'] ** 2 + c['ny'] ** 2); g = (not r['st']) and dev.max() / len(dev) <= 1e-6 and dev[-1] <= 1e-6; oki &= g
    pr(f"  {nm}: max |n - z| {dev.max():.2e}, na obieg {dev.max() / len(dev):.2e}, cykle {len(dev)} {r['st'] or ''} {'T' if g else 'N'}")
pr(f"H904i: {'TAK' if oki else 'NIE'}")
pr("=== H904ii (GLOWNA, bramka ii): jeden spin, |Omega_S / Omega_A - 1| <= 0,01 i |Omega_n / Omega_A - 1| <= 0,01 ===")
okii = True
for sp in ('H', 'P'):
    for n in (1, 2):
        for tl in (30, 60, 90):
            r = R.get(f"S_{sp}_S1_n{n}_t{tl}")
            if not r or r['st']: okii = False; pr(f"  {sp} n{n} t{tl}: brak / {r['st'] if r else ''} N"); continue
            q = prec(r); L0 = n * np.sqrt(1 - 0.36); r3K = MU[sp] ** 3 / (n ** 3 * L0 ** 3); k2 = r['h']['k2']
            OA = k2 * r3K * q['J0']; OAm = k2 * q['r3'] * q['J0']; a = q['OS2'] / OA - 1; b = q['On'] / OA - 1; g = abs(a) <= 0.01 and abs(b) <= 0.01; okii &= g
            ang0 = np.degrees(np.arccos(q['S2'][0] @ q['n'][0] / 0.5)); ang1 = np.degrees(np.arccos(np.clip(q['S2'][-1] @ q['n'][-1] / 0.5, -1, 1)))
            pr(f"  {sp} n{n} kat {tl:2d}: Omega_A {OA:.6e} (z <r^-3> zmierz. {OAm:.6e}), Omega_S {q['OS2']:.6e} ({a:+.2e}), Omega_n {q['On']:.6e} ({b:+.2e}),"
               f" precesja w biegu {q['On'] * r['c']['t'][-1]:.3f} rad, |dJ|/|J| {q['dJ']:.1e}, kat S-n {ang0:.2f} -> {ang1:.2f} st {'T' if g else 'N'}")
pr(f"H904ii: {'TAK' if okii else 'NIE'}")
pr("=== H904j: |J(t) - J(0)| / |J(0)| <= 1e-3 (S, F, T) ===")
okj = True
for nm, r in R.items():
    if r['arm'] not in ('S', 'F', 'T'): continue
    if r['st']: okj = False; pr(f"  {nm}: {r['st']} N"); continue
    q = prec(r); g = q['dJ'] <= 1e-3; okj &= g
    if not g or r['arm'] != 'S': pr(f"  {nm}: |dJ|/|J| {q['dJ']:.2e} {'T' if g else 'N'}")
pr(f"  S: max |dJ|/|J| {max(prec(r)['dJ'] for r in R.values() if r['arm'] == 'S' and not r['st']):.2e}")
pr(f"H904j: {'TAK' if okj else 'NIE'}")
pr("=== H904f: dwa spiny (kat 60, n 1) -- raport temp precesji wokol J ===")
for nm, r in R.items():
    if r['arm'] != 'F' or r['st']: continue
    q = prec(r); k1, k2 = r['h']['k1'], r['h']['k2']; L0 = 0.8; r3K = MU[r['sp']] ** 3 / L0 ** 3
    pr(f"  {nm}: Omega_n {q['On']:+.6e}, Omega_S1 {q['OS1']:+.6e}, Omega_S2 {q['OS2']:+.6e}; k1 <r^-3> |J| {k1 * r3K * q['J0']:.3e}, k2 <r^-3> |J| {k2 * r3K * q['J0']:.3e}; |J| {q['J0']:.4f}, |dJ|/|J| {q['dJ']:.1e}")
pr("=== RAPORT T: spin wzdluz L z sila (SOF 1, kat 0): przesuniecie energii EH wobec kanalu Z (srednie ostatnich 20 % cykli) i <H_SO>_K ===")
for sp, chs in (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs'))):
    z = R.get(f"T_{sp}_Z_n1_t0")
    for ch in chs:
        r = R.get(f"T_{sp}_{ch}_n1_t0")
        if not r or not z or r['st'] or z['st']: pr(f"  {sp} {ch}: brak / STOP"); continue
        m = max(1, len(r['c']['k']) // 5); mz = max(1, len(z['c']['k']) // 5); dE = r['c']['EH'][-m:].mean() - z['c']['EH'][-mz:].mean()
        ms = {'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}[ch]; L0 = 0.8; r3K = MU[sp] ** 3 / L0 ** 3
        hso = (r['h']['k1'] * ms[0] + r['h']['k2'] * ms[1]) * L0 * r3K; Jd = r['c']['J_tot'][-m:].mean() - z['c']['J_tot'][-mz:].mean()
        pr(f"  {sp} {ch:3s}: dEH {dE:+.6e} Ha = {dE * HA_MHZ:+.2f} MHz = {dE * HA_EV * 1e6:+.3f} ueV; <H_SO>_K {hso:+.6e} Ha = {hso * HA_MHZ:+.2f} MHz = {hso * HA_EV * 1e6:+.3f} ueV;"
           f" dJ_tot {Jd:+.2e}; E (bez H_SO) kanal - Z {r['c']['E'][-m:].mean() - z['c']['E'][-mz:].mean():+.3e}")
pr("=== wszystkie biegi: STOP ===")
for nm, r in R.items():
    if r['st']: pr(f"  {nm}: {r['st']}")
pr(f"  biegi {len(R)}, STOP {sum(1 for r in R.values() if r['st'])}")
