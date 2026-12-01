# Audit 906: rules H906w, s, a, l + Ps report + lines (pre-registered in prereg906.txt); H906b checked before the runs (UZUPELNIENIE).
# R_ref as in ../section-894/ana894.py; dphi_S = 2 pi (L / sqrt(L^2 - alpha^2) - 1).
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def dphiS(C, L): al = 1 / C; return 2 * math.pi * (L / math.sqrt(L * L - al * al) - 1)
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; h, c, st = load(p); n_ = len(c['t']); sp, ch, ns, ls, kt = nm.split('_')
    r = dict(name=nm, sp=sp, ch=ch, n=int(ns[1:]), Li=int(ls[1:]) / 2, k={'k05': 0.5, 'k10': 1.0, 'k20': 2.0}[kt], st=st, ncyc=n_)
    if n_ >= 10:
        M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_)
        Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Lk = c['L'][k0:].mean()
        r.update(mu=mu, M=M, C=h['C'], Jt=Jt, Jk=Jp[k0:].mean(), Lk=Lk, Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, Lk), dph=c['dtheta-2pi'][k0:].mean(),
                 dS=dphiS(h['C'], Lk), dr=Jp[int(0.9 * n_):].mean() - Jp[int(0.7 * n_):k0].mean(), tend=c['t'][-1])
    R[nm] = r
pr(f"=== wszystkie biegi ({len(R)}) ===")
for k in sorted(R):
    r = R[k]
    if 'Ek' not in r: pr(f"  {k:16s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {k:16s} J_tot-n {r['Jt'] - r['n']:+.3e} J_phi-n {r['Jk'] - r['n']:+.3e} dryf {r['dr']:+.1e} L_k/L_imp {r['Lk'] / r['Li']:.6f} E_k {r['Ek']:.11f} D {r['D']:+.5e}"
       f" R_ref {r['Rr']:+.5e} dphi {r['dph']:.5e} dphi_S {r['dS']:.5e} t_k {r['tend']:.0f} {r['st'] or ''}")
KS = ('k05', 'k10', 'k20'); ST = ((1, 1), (2, 1), (2, 3), (3, 1), (3, 3), (3, 5)); FIT = {}
def series(sp, ch, n, l2):
    rs = [R.get(f"{sp}_{ch}_n{n}_L{l2}_{kt}") for kt in KS]
    if any(r is None or 'Ek' not in r or r['st'] for r in rs): return None
    x = np.array([r['k'] for r in rs]); b, R0 = np.polyfit(x, [r['D'] for r in rs], 1); be, E0 = np.polyfit(x, [r['Ek'] for r in rs], 1); bp, P0 = np.polyfit(x, [r['dph'] for r in rs], 1)
    return dict(rs=rs, R0=R0, b=b, E0=E0, P0=P0, Rr=np.mean([r['Rr'] for r in rs]), dS=np.mean([r['dS'] for r in rs]), locks=[abs(r['dr']) < 1e-6 for r in rs])
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        for n, l2 in ST:
            if ch != 'Z' and n > 2: continue
            FIT[(sp, ch, n, l2)] = series(sp, ch, n, l2)
pr("=== H906w: wodor bez STOP i blokada we wszystkich biegach ===")
H = [r for r in R.values() if r['sp'] == 'H']; bad = [r['name'] for r in H if r['st'] or 'dr' not in r or abs(r['dr']) >= 1e-6]
def why(b): r = R[b]; return r['st'] or ('dryf %.1e' % r['dr'] if 'dr' in r else 'brak')
okw = len(H) == 36 and not bad; pr("  biegi %d, zle: %s" % (len(H), ', '.join('%s (%s)' % (b, why(b)) for b in bad) or 'brak'))
pr(f"H906w: {'TAK' if okw else 'NIE'}")
def rule(sp, label):
    ok_s = ok_a = True; pr(f"=== {label} ===")
    for ch in CHS[sp]:
        for n, l2 in ST:
            if ch != 'Z' and n > 2: continue
            f = FIT[(sp, ch, n, l2)]
            if f is None: ok_s = ok_a = False; pr(f"  {ch:3s} ({n}, {l2}/2): brak / STOP N"); continue
            gs = abs(f['R0'] - f['Rr']) <= 0.01 * abs(f['Rr']); ga = f['P0'] > 0 and abs(f['P0'] / f['dS'] - 1) <= 0.01; ok_s &= gs; ok_a &= ga
            pr(f"  {ch:3s} ({n}, {l2}/2): R0 {f['R0']:+.5e} R_ref {f['Rr']:+.5e} R0/R_ref {f['R0'] / f['Rr']:.5f} {'T' if gs else 'N'} | dphi0 {f['P0']:.5e} dphi_S {f['dS']:.5e}"
               f" iloraz {f['P0'] / f['dS']:.5f} {'T' if ga else 'N'} | blokady {''.join('T' if l else 'N' for l in f['locks'])} | E0 {f['E0']:.11f}")
    return ok_s, ok_a
oks, oka = rule('H', 'H906s (GLOWNA S) i H906a (GLOWNA A): wodor')
pr(f"H906s: {'TAK' if oks else 'NIE'}"); pr(f"H906a: {'TAK' if oka else 'NIE'}")
pr("=== H906l: wodor |L_k / L_imp - 1| <= 1e-3 ===")
okl = all('Lk' in r and abs(r['Lk'] / r['Li'] - 1) <= 1e-3 for r in H); pr(f"  max |L_k / L_imp - 1| {max(abs(r['Lk'] / r['Li'] - 1) for r in H if 'Lk' in r):.2e}")
pr(f"H906l: {'TAK' if okl else 'NIE'}")
rule('P', 'Ps (tylko raport): R0 / R_ref i dphi0 / dphi_S')
P = [r for r in R.values() if r['sp'] == 'P']
pr(f"  Ps: STOP {sum(1 for r in P if r['st'])} / {len(P)}, bez blokady {sum(1 for r in P if 'dr' in r and abs(r['dr']) >= 1e-6)}, max |L_k / L_imp - 1| {max((abs(r['Lk'] / r['Li'] - 1) for r in P if 'Lk' in r), default=float('nan')):.2e}")
pr("=== LINIE (E0 z ekstrapolacji kappa -> 0) ===")
def line(sp, ch, a, b):
    fa, fb = FIT.get((sp, ch) + a), FIT.get((sp, ch) + b)
    return None if fa is None or fb is None else fb['E0'] - fa['E0']
for sp in ('H', 'P'):
    fs = {}
    for ch in CHS[sp]:
        dE = line(sp, ch, (1, 1), (2, 1))
        if dE is None: pr(f"  {sp} {ch}: (1, 1/2) -> (2, 1/2) brak"); continue
        f = dE * HA_MHZ; fs[ch] = f; dev = f - REF[sp]
        pr(f"  {sp} {ch:3s} (1, 1/2) -> (2, 1/2): {f:,.1f} MHz = {2.99792458e11 / f:.4f} nm = {dE * HA_EV:.6f} eV; wobec pomiaru {dev:+,.1f} MHz = {dev / REF[sp]:+.2e} = {dev / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
    if sp == 'H' and 'F0' in fs and 'F1' in fs: pr(f"  wodor F=1 - F=0: {fs['F1'] - fs['F0']:+.1f} MHz (pomiar -1242,85)")
    if sp == 'P' and 'pPs' in fs and 'oPs' in fs: pr(f"  o-Ps - p-Ps: {fs['oPs'] - fs['pPs']:+.1f} MHz")
pr("=== ODSTEPY (2, 1/2) - (2, 3/2) i n = 3 (E(L wieksze) - E(L mniejsze)) ===")
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        for a, b in (((2, 1), (2, 3)), ((3, 1), (3, 3)), ((3, 3), (3, 5))):
            dE = line(sp, ch, a, b)
            if dE is None: continue
            pr(f"  {sp} {ch:3s} ({b[0]}, {b[1]}/2) - ({a[0]}, {a[1]}/2): {dE * HA_MHZ:+,.2f} MHz = {dE * HA_EV * 1e6:+.3f} ueV = {dE * HA_EV:+.4e} eV"
               + ("  (porownawczo 2P3/2 - 2P1/2 = 10 969,045 MHz, Hagley i Pipkin 1994)" if sp == 'H' and a == (2, 1) else ''))
