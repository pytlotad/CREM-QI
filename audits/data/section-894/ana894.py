# Audit 894: corrected energy (EFIX) + canonical clock (CANON), MODE 1 locks -- verdicts H894e, s, p, b, j, k + report -> out/ana894.txt.
# Written after prereg894.txt and the launch, before any result.  Energy for D and lines: column EJ (= E with EFIX, printed with 12 digits;
# column E has 10).  892 / 890 lock offsets read from ../section-892/out/ana892.txt.
import os, glob, math, re, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
def load(p):
    hdr = {}; rows = []; cols = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def summ(p, name):
    h, c = load(p); n = len(c['t'])
    if n < 10: return None
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Lk = c['L'][k0:].mean()
    return dict(name=name, sp='H' if h['M1'] > 2 else 'P', mu=mu, M=M, C=h['C'], n=round(h['N0']), e=h['E0'], kap=h['KAPPA'], Jt=Jt, Jk=Jp[k0:].mean(), dJ=c['dJ'][k0:].mean(),
                sk=(c['J_tot'] - Jp)[k0:].mean(), Lk=Lk, L0=h['N0'] * math.sqrt(1 - h['E0'] ** 2), Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, Lk),
                dr=Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean(), sEj=np.median(c['sEj'][k0:]), dE=np.max(np.abs(c['E'] - c['EJ'])), tend=c['t'][-1])
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    r = summ(p, os.path.basename(p)[:-4])
    if r: R[r['name']] = r
pr("=== wszystkie biegi ===")
for k in sorted(R):
    r = R[k]; pr(f"  {k:10s} J_tot - n {r['Jt'] - r['n']:+.3e} dJ {r['dJ']:.3e} J_phi - n {r['Jk'] - r['n']:+.3e} dryf {r['dr']:+.1e} s_k {r['sk']:.4e} L_k/L0 {r['Lk'] / r['L0']:.5f}"
                 f"  E_k {r['Ek']:.11f}  D {r['D']:+.4e} R_ref {r['Rr']:+.4e} (D/R_ref {r['D'] / r['Rr']:.4f})  sEj {r['sEj']:.2e}  |E-EJ| {r['dE']:.1e}  t_k {r['tend']:.0f}")
okE = all(r['dE'] < 1e-14 for r in R.values()) and len(R) == 42
pr(f"H894e (42): {'TAK' if okE else 'NIE'}  (max |E - EJ| {max(r['dE'] for r in R.values()):.2e}; liczba biegow z danymi {len(R)})")
KS = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; FIT = {}
def series(tag, ch):
    rs = [R.get(f'{tag}_{ch}_{kt}') for kt, _ in KS]
    if any(r is None for r in rs): return None
    x = np.array([k for _, k in KS]); b, R0 = np.polyfit(x, [r['D'] for r in rs], 1); be, E0 = np.polyfit(x, [r['Ek'] for r in rs], 1)
    return dict(rs=rs, R0=R0, b=b, E0=E0, Rr=np.mean([r['Rr'] for r in rs]), locks=[abs(r['dr']) < 1e-6 for r in rs])
oks = okp = okb = okj = okk = True
pr("=== R0 (kappa -> 0) wobec R_ref ===")
for sp, tags in (('H', ('W1', 'W2', 'C')), ('P', ('P1', 'P2', 'CP'))):
    for tag in tags:
        for ch in CHS[sp]:
            if tag in ('C', 'CP'):
                r = R.get(f'{tag}_{ch}'); f = None if r is None else dict(R0=r['D'], Rr=r['Rr'], E0=r['Ek'], locks=[abs(r['dr']) < 1e-6], b=float('nan'))
            else: f = series(tag, ch)
            if f is None: pr(f"  {tag} {ch}: brak danych"); g = False
            else:
                g = abs(f['R0'] - f['Rr']) < 0.01 * abs(f['Rr']); FIT[(tag, ch)] = f
                pr(f"  {tag:2s} {ch:3s}: R0 {f['R0']:+.5e} b {f['b']:+.3e}  R_ref {f['Rr']:+.5e}  R0/R_ref {f['R0'] / f['Rr']:.5f} {'T' if g else 'N'}  blokady {''.join('T' if l else 'N' for l in f['locks'])}")
            if sp == 'H': oks &= g
            else: okp &= g
            if tag in ('P1', 'P2'): okb &= f is not None and all(f['locks'])
pr(f"H894s (GLOWNA S, 9): {'TAK' if oks else 'NIE'}"); pr(f"H894p (9): {'TAK' if okp else 'NIE'}"); pr(f"H894b (18): {'TAK' if okb else 'NIE'}")
pr("=== H894j: Ps odstep blokady ~ 1 / kappa ===")
for tag in ('P1', 'P2'):
    for ch in CHS['P']:
        f = FIT.get((tag, ch))
        if f is None: okj = False; continue
        o = [r['Jk'] - r['n'] for r in f['rs']]; q5, q2 = o[0] / o[1], o[2] / o[1]; g = 1.8 <= q5 <= 2.2 and 0.45 <= q2 <= 0.55; okj &= g
        pr(f"  {tag} {ch:3s}: J_phi - n {o[0]:+.3e} / {o[1]:+.3e} / {o[2]:+.3e}  k0,5/k1 {q5:.3f} k2/k1 {q2:.3f} {'T' if g else 'N'}  dryf {', '.join(f'{r['dr']:+.1e}' for r in f['rs'])}")
pr(f"H894j (6): {'TAK' if okj else 'NIE'}")
pr("=== H894k: wodor, odstep blokady wobec zegara mechanicznego (892 / 890) ===")
t892 = open(os.path.join(D, '..', 'section-892', 'out', 'ana892.txt')).read()
def old(nm): return float(re.search(rf"  {re.escape(nm)}\s+n \d e [0-9.]+ kappa \S+\s+J_k - n ([-+0-9.e]+)", t892).group(1))
for ch in CHS['H']:
    for new, oldn in ((f'W1_{ch}_k05', f'W1_{ch}_k05'), (f'W1_{ch}_k10', f'W1_{ch}_k10'), (f'W1_{ch}_k20', f'W1_{ch}_k20'), (f'W2_{ch}_k05', f'W2_{ch}_k05'),
                      (f'W2_{ch}_k10', f'W2_{ch}_k10(890)'), (f'W2_{ch}_k20', f'W2_{ch}_k20'), (f'C_{ch}', f'C1_{ch}(890)')):
        r = R.get(new)
        if r is None: okk = False; continue
        o = old(oldn); d = (r['Jk'] - r['n']) - o; g = abs(d) < 1e-6; okk &= g
        pr(f"  {new:10s}: J_phi - n {r['Jk'] - r['n']:+.4e} (zegar mechaniczny {o:+.4e}) roznica {d:+.2e} {'T' if g else 'N'}")
pr(f"H894k: {'TAK' if okk else 'NIE'}")
pr("=== linie kolowa n = 1 (k 1) -> elipsa n = 2 (E0, kappa -> 0) ===")
LN = {}
for sp, (tc, te) in (('H', ('C', 'W2')), ('P', ('CP', 'P2'))):
    for ch in CHS[sp]:
        a, b = FIT.get((tc, ch)), FIT.get((te, ch))
        if a is None or b is None: pr(f"  {sp} {ch}: brak danych"); continue
        e = b['E0'] - a['E0']; m = e * HA_MHZ; ref = REF[sp]; LN[(sp, ch)] = m
        pr(f"  {sp} {ch:3s}: {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV"
           f"{'' if all(b['locks']) and all(a['locks']) else '  (bez blokady -- tylko raport)'}")
if ('H', 'F1') in LN: pr(f"  F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.1f} MHz (pomiar -1242,85)")
if ('P', 'oPs') in LN: pr(f"  o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.1f} MHz")
