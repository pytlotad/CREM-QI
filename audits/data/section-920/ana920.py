# Audit 920: rules H920b, c, j, l, t, s, L, f, n + report (pre-registered in prereg920.txt).  Measures / limits from ../section-911/ana911.py with the
# Eev column (as 916-918); engine components from ../section-912/out/p912_*.txt; K controls and 919 torques from ../section-919/runs/runs919.tar.xz.
import os, math, tarfile, numpy as np
D920 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D920, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D920; __file__ = os.path.join(D, 'ana920.py')
O = os.path.join(D, 'out', 'runs'); _load = load; TW = 2 * math.pi
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
M2E = HA_EV * 1e6; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
U = {'Z': None, 'F0': 'U0', 'F1': 'U1', 'pPs': 'U0', 'oPs': 'U1'}
CEN = 2466061413.187035; MEAS = {'Z': CEN, 'F1': CEN - 310.712, 'F0': CEN + 932.137, 'oPs': 1233607216.4, 'pPs': None}
T919 = tarfile.open(os.path.join(D, '..', 'section-919', 'runs', 'runs919.tar.xz'))
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
nmof = lambda sp, ch, n, q, kt: f"{ARM[ch]}_{sp}_{ch}_n{n}_L1_q{q}_{kt}"
# --- H920b
pr("=== H920b: kontrola K (PCOR 0, PHD 1) = archiwum 919 bajtowo ===")
nb = 0
for sp in ('H', 'P'):
    for ch in CH[sp]:
        nm = nmof(sp, ch, 1, 10, 'k10'); p = os.path.join(O, f"K_{nm}.txt")
        g = os.path.exists(p) and open(p, 'rb').read() == T919.extractfile(f"runs/P_{nm}.txt").read(); nb += g; pr(f"  K_{nm}: {'IDENT' if g else 'ROZNE / brak'}")
pr(f"H920b: {'TAK' if nb == 5 else 'NIE'} ({nb} / 5)")
# --- per-run clocks (P runs), identity check
def runinfo(lines, n):
    h, c, st = load(lines); k = len(c['t'])
    if k < 10: return None
    i0 = int(0.8 * k); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW; Jp = c['J_tot'] - spin
    res = c['dps'][1:] - (c['A'][1:] - spin[1:]) - p[:-1] * c['Jr'][1:]
    t = lambda x: x[i0:].mean()
    return dict(st=st, idmax=np.max(np.abs(res)), Jp=t(Jp) - n, Jt=t(c['J_tot']) - n, L=t(c['L']) - 0.5, p=t(p), yps=t(c['dps'] / (1 + p)) - n, xps=t(c['dps']) - n,
                xch=t(c['dpr']) - np.round(t(c['dpr'])), thps=t(c['thps']), thch=t(c['thch']), Nps=t(c['Nps']), Nch=t(c['Nch']), Jr=t(c['Jr']))
RI = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n in (1, 2):
            for q in QS:
                for kt, _ in KT[n]:
                    p = os.path.join(O, f"P_{nmof(sp, ch, n, q, kt)}.txt")
                    if os.path.exists(p): RI[(sp, ch, n, q, kt)] = runinfo(open(p), n)
pr("=== per bieg P (srednie ostatnich 20 % cykli) ===")
for (sp, ch, n, q, kt), r in sorted(RI.items()):
    if r is None: pr(f"  {sp} {ch} n{n} q{q} {kt}: za malo cykli"); continue
    pr(f"  {sp} {ch:3s} n{n} q{q:3d} {kt}: J_p - n {r['Jp']:+.2e} J_tot - n {r['Jt']:+.2e} L - 1/2 {r['L']:+.2e} p {r['p']:+.2e} | y_psi {r['yps']:+.2e} x_psi {r['xps']:+.2e}"
       f" x_chi {r['xch']:+.2e} | thps {r['thps']:+.4f} thch {r['thch']:+.4f} | Nps {r['Nps']:+.3e} Nch {r['Nch']:+.3e} | id max {r['idmax']:.1e} {r['st'] or ''}")
def hrule(lab, fn, ns=(1,)):
    ok = {}
    for ch in CH['H']:
        v = [fn(r) for (sp, c_, n, q, kt), r in RI.items() if sp == 'H' and c_ == ch and n in ns and r is not None]
        ok[ch] = len(v) == 9 * len(ns) and all(v)
        pr(f"  {ch:3s}: {sum(v)} / {len(v)} {'T' if ok[ch] else 'N'}")
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(ok.values()) else 'NIE'}"); return ok
pr("=== H920c: |dps - (A - spin) - p_{k-1} Jr_k| <= 1e-9 w kazdym cyklu k >= 2 (wodor 1S i 2S) ===")
for ch in CH['H']: pr(f"  {ch:3s}: max " + f"{max(r['idmax'] for (sp, c_, n, q, kt), r in RI.items() if sp == 'H' and c_ == ch and r is not None):.2e}")
hrule('H920c', lambda r: r['idmax'] <= 1e-9, (1, 2))
pr("=== H920j (GLOWNA J): |J_p - n| <= 2e-5 w 1S (9 biegow P) ===")
for ch in CH['H']:
    v = [RI[('H', ch, 1, q, kt)]['Jp'] for q in QS for kt, _ in KT[1] if RI.get(('H', ch, 1, q, kt))]; pr(f"  {ch:3s}: J_p - n od {min(v):+.2e} do {max(v):+.2e}")
okj = hrule('H920j', lambda r: abs(r['Jp']) <= 2e-5)
pr("=== H920l: |L - 1/2| <= 5e-5 w 1S (9 biegow P) ===")
for ch in CH['H']:
    v = [RI[('H', ch, 1, q, kt)]['L'] for q in QS for kt, _ in KT[1] if RI.get(('H', ch, 1, q, kt))]; pr(f"  {ch:3s}: L - 1/2 od {min(v):+.2e} do {max(v):+.2e}")
hrule('H920l', lambda r: abs(r['L']) <= 5e-5)
pr("=== H920t: |Nps| <= 0,2 |Nps(919)| w 1S k 1 przy q 10 / 30 / 100 ===")
okt = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        g = True; out = []
        for q in QS:
            h, c, _ = load(T919.extractfile(f"runs/P_{nmof(sp, ch, 1, q, 'k10')}.txt").readlines()); i0 = int(0.8 * len(c['t'])); n9 = c['Nps'][i0:].mean()
            r = RI.get((sp, ch, 1, q, 'k10')); ok = r is not None and abs(r['Nps']) <= 0.2 * abs(n9); g &= ok
            out.append(f"q{q} {r['Nps'] if r else float('nan'):+.3e} (919 {n9:+.3e}, Nch {r['Nch'] if r else float('nan'):+.3e}) {'T' if ok else 'N'}")
        okt[ch] = g; pr(f"  {sp} {ch:3s}: " + '; '.join(out))
pr("H920t: " + ', '.join(f"{c} {'T' if okt[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okt[c] for c in CH['H']) else 'NIE'}")
# --- lock series P (H) and C (H/2), as ana918
def series(src, sp, ch, n):
    F = {}
    for q in QS:
        rs = []
        for kt, v in KT[n]:
            nm = nmof(sp, ch, n, q, kt); p = os.path.join(O, f"{src}_{nm}.txt")
            rs.append(meas(nm, open(p).readlines(), n, 0.5, v) if os.path.exists(p) else None)
        F[q] = serq(rs)
        if F[q] is None: return None
    r0 = F[10]['rs'][0]; return dict(F=F, R00=lim(F, 'R0'), Rn=Rref(r0['mu'], r0['M'], r0['C'], float(n), 0.5), held=all(F[q]['held'] for q in QS))
def comp(sp, ch, n, R00):
    k = f"n{n}_L1"; Fe, Fc = EA[sp]['F_' + k], EB[sp]['F_' + k]; u = EA[sp][U[ch] + '_' + k] if U[ch] else 0.0
    return dict(d=s2 * R00 * HA_MHZ, Fc=Fc, I=Fe + u - Fc, Fe=Fe, u=u)
SR = {}
for src, ns in (('P', (1, 2)), ('C', (1,))):
    for sp in ('H', 'P'):
        for ch in CH[sp]:
            for n in ns: SR[(src, ch, n)] = series(src, sp, ch, n)
pr("=== granice blokady (Eev): R0 po k przy q 10 / 30 / 100, R00, s^2 D00_ev - F_cl; L_k, J_tot - n przy k srodkowym ===")
DV = {}
for src, ns in (('P', (1, 2)), ('C', (1,))):
    for sp in ('H', 'P'):
        for ch in CH[sp]:
            for n in ns:
                R = SR[(src, ch, n)]
                if R is None: pr(f"  {src} {sp} {ch} ({n}, 1/2): brak / STOP"); continue
                c = comp(sp, ch, n, R['R00']); DV[(src, ch, n)] = MZ2E(c['d'] - c['Fc'])
                pr(f"  {src} {sp} {ch:3s} ({n}, 1/2): R0 " + ' / '.join(f"{R['F'][q]['R0']:+.6e}" for q in QS) + f" | R00 {R['R00']:+.8e} | s^2 D00_ev - F_cl {c['d'] - c['Fc']:+,.3f} MHz"
                   f" = {DV[(src, ch, n)]:+.3f} ueV | L_k - 1/2 " + ' / '.join(f"{R['F'][q]['rs'][1]['Lk'] - 0.5:+.2e}" for q in QS) + " | J_tot - n "
                   + ' / '.join(f"{R['F'][q]['rs'][1]['Jt'] - n:+.1e}" for q in QS) + f" | trzymanie {'T' if R['held'] else 'N'}")
pr("=== H920s (GLOWNA S): |s^2 D00_ev - F_cl| <= 0,3 ueV w 1S i 2S przy H (918: 1S +0,92 / +1,19 / +1,20, 2S +0,12 / +0,14 / +0,13) ===")
oks = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        v = [DV.get(('P', ch, n)) for n in (1, 2)]; oks[ch] = all(x is not None and abs(x) <= 0.3 for x in v)
        pr(f"  {sp} {ch:3s}: 1S " + (f"{v[0]:+.3f}" if v[0] is not None else 'brak') + ", 2S " + (f"{v[1]:+.3f}" if v[1] is not None else 'brak') + f" ueV {'T' if oks[ch] else 'N'}")
pr("H920s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(oks[c] for c in CH['H']) else 'NIE'}")
pr("=== H920L (GLOWNA L): linia 1S-2S z granic przy H, |nu / nu_pom - 1| <= 1e-8; RAPORT: 1S przy H -> 0 (2 C - P), 2S przy H ===")
okl = {}; LN = {}
for sp in ('H', 'P'):
    B = EA[sp]['binding_MHz']
    for ch in CH[sp]:
        if SR[('P', ch, 1)] is None or SR[('P', ch, 2)] is None: okl[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        b = comp(sp, ch, 2, SR[('P', ch, 2)]['R00']); m = MEAS[ch]; out = {}
        R1 = {'H': SR[('P', ch, 1)]['R00']}
        if SR[('C', ch, 1)] is not None: R1['H/2'] = SR[('C', ch, 1)]['R00']; R1['H->0'] = 2 * R1['H/2'] - R1['H']
        for lab, r in R1.items(): a = comp(sp, ch, 1, r); out[lab] = 0.75 * B + (b['d'] + b['I']) - (a['d'] + a['I'])
        LN[ch] = out
        for lab, nu in out.items():
            s = f"  {sp} {ch:3s} 1S {lab:5s}: {nu:,.3f} MHz = {2.99792458e11 / nu:.6f} nm = {nu / HA_MHZ * HA_EV:.8f} eV"
            if m: s += f"; wobec pomiaru {nu - m:+,.3f} MHz = {(nu - m) / m:+.3e} = {MZ2E(nu - m):+.3f} ueV"
            if lab == 'H' and sp == 'H': okl[ch] = abs(nu - m) <= 1e-8 * m; s += f" {'T' if okl[ch] else 'N'}"
            pr(s)
pr("H920L: " + ', '.join(f"{c} {'T' if okl.get(c) else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okl.get(c) for c in CH['H']) else 'NIE'}")
if 'F1' in LN and 'F0' in LN:
    dp = LN['F1']['H'] - LN['F0']['H']; okf = abs(dp + 1242.85) <= 1.0
    pr(f"=== H920f: F=1 - F=0 przy H {dp:+,.3f} MHz = {MZ2E(dp):+.4f} ueV (pomiar -1 242,85)" + (f"; przy H -> 0 {LN['F1']['H->0'] - LN['F0']['H->0']:+,.3f} MHz" if 'H->0' in LN['F1'] else '') + f" {'T' if okf else 'N'}")
    pr(f"H920f: {'TAK' if okf else 'NIE'}")
if 'oPs' in LN and 'pPs' in LN: pr(f"  Ps o-Ps - p-Ps przy H: {LN['oPs']['H'] - LN['pPs']['H']:+,.3f} MHz")
pr("=== H920n: |(s^2 D00_ev - F_cl)(1S, C H/2) - (1S, P H)| <= 0,1 ueV ===")
okn = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        x, y = DV.get(('C', ch, 1)), DV.get(('P', ch, 1))
        if x is None or y is None: okn[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        okn[ch] = abs(x - y) <= 0.1; pr(f"  {sp} {ch:3s}: H {y:+.3f}, H/2 {x:+.3f}, roznica {x - y:+.3f} ueV {'T' if okn[ch] else 'N'} | H -> 0 {2 * x - y:+.3f} ueV")
pr("H920n: " + ', '.join(f"{c} {'T' if okn[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okn[c] for c in CH['H']) else 'NIE'}")
pr("=== RAPORT: rozklad granic (po kappa -> 0) na polozenie [R_ref(J, L) - R_ref(n, 1/2)] i energie [D - R_ref(J, L)], q -> 0 liniowo [ueV] ===")
def k0(f, fn): return np.polyfit([r['k'] for r in f['rs']], [fn(r) for r in f['rs']], 1)[1]
for src, ns in (('P', (1, 2)), ('C', (1,))):
    for sp in ('H', 'P'):
        for ch in CH[sp]:
            for n in ns:
                R = SR[(src, ch, n)]
                if R is None: continue
                Rn = lambda r: Rref(r['mu'], r['M'], r['C'], float(n), 0.5)
                pos = [k0(R['F'][q], lambda r: (Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rn(r)) * M2E) for q in QS]
                ene = [k0(R['F'][q], lambda r: (r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk'])) * M2E) for q in QS]
                pr(f"  {src} {sp} {ch:3s} ({n}, 1/2): polozenie q 10/30/100 " + ' / '.join(f"{x:+.3f}" for x in pos) + f" (q->0 {np.polyfit(QS, pos, 1)[1]:+.3f}) | energia "
                   + ' / '.join(f"{x:+.3f}" for x in ene) + f" (q->0 {np.polyfit(QS, ene, 1)[1]:+.3f})")
