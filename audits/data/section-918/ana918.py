# Audit 918 (918a): rules H918b, c, p, a, s, l, f, n + report (pre-registered in prereg918.txt).  Measures / limits from ../section-911/ana911.py
# with the Eev column (as 916 / 917); engine components from ../section-912/out/p912_*.txt (as 912 / 916); K controls against runs916.tar.xz.
import os, math, tarfile, numpy as np
D918 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D918, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D918; __file__ = os.path.join(D, 'ana918.py')
O = os.path.join(D, 'out', 'runs'); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
M2E = HA_EV * 1e6; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6   # Ha -> ueV, MHz -> ueV
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
U = {'Z': None, 'F0': 'U0', 'F1': 'U1', 'pPs': 'U0', 'oPs': 'U1'}
CEN = 2466061413.187035; MEAS = {'Z': CEN, 'F1': CEN - 310.712, 'F0': CEN + 932.137, 'oPs': 1233607216.4, 'pPs': None}
TF = tarfile.open(os.path.join(D, '..', 'section-916', 'runs', 'runs916.tar.xz'))
def rows(p):
    h, c, st = load(open(p)); return h, c, st
def Lstart(p): return rows(p)[1]['L'][0]
# --- H918b
pr("=== H918b: kontrola K (PSTART 0) = archiwum 916 bajtowo ===")
nb = 0
for sp in ('H', 'P'):
    for ch in CH[sp]:
        nm = f"{ARM[ch]}_{sp}_{ch}_n1_L1_q10_k10"; p = os.path.join(O, f"K_{nm}.txt")
        g = os.path.exists(p) and open(p, 'rb').read() == TF.extractfile(f"runs/{nm}.txt").read(); nb += g; pr(f"  K_{nm}: {'IDENT' if g else 'ROZNE / brak'}")
pr(f"H918b: {'TAK' if nb == 5 else 'NIE'} ({nb} / 5)")
# --- A
pr("=== A: orbita swobodna przy J_tot = n, PSTART 1 ===")
A = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n in (1, 2):
            p = os.path.join(O, f"A_{ARM[ch]}_{sp}_{ch}_n{n}_L1.txt")
            if not os.path.exists(p): pr(f"  {sp} {ch} n{n}: brak"); continue
            h, c, st = load(open(p)); n_ = len(c['t'])
            if n_ < 10: pr(f"  {sp} {ch} n{n}: za malo cykli {st}"); continue
            M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a_, b_ = int(0.7 * n_), int(0.9 * n_)
            J = c['J_tot'][k0:].mean(); L = c['L'][k0:].mean(); E = c['EJ'][k0:].mean(); Dv = E + mu / (2 * J * J)
            r = dict(J=J, L=L, L0=c['L'][0], Dv=Dv, de=(Dv - Rref(mu, M, h['C'], J, L)) * M2E, dn=(Dv - Rref(mu, M, h['C'], float(n), 0.5)) * M2E, st=st,
                     dJ=c['J_tot'][b_:].mean() - c['J_tot'][a_:k0].mean()); A[(ch, n)] = r
            pr(f"  {sp} {ch:3s} n{n}: J_tot - n {J - n:+.2e} (dryf {r['dJ']:+.1e}) L_start {r['L0']:.9f} L {L:.9f} D_ev {Dv:+.8e} delta_ev (R_ref(J, L)) {r['de']:+.3f} ueV,"
               f" delta_n (R_ref(n, 1/2)) {r['dn']:+.3f} ueV {st or ''}")
pr("=== H918c: |J_tot - n| <= 1e-4 w A (wodor 1S, 2S) ===")
okc = {ch: all((ch, n) in A and abs(A[(ch, n)]['J'] - n) <= 1e-4 and not A[(ch, n)]['st'] for n in (1, 2)) for ch in CH['H']}
pr("  " + ', '.join(f"{ch} " + ' / '.join(f"{A[(ch, n)]['J'] - n:+.1e}" for n in (1, 2) if (ch, n) in A) + f" {'T' if okc[ch] else 'N'}" for ch in CH['H']))
pr(f"H918c: {'TAK' if all(okc.values()) else 'NIE'}   (Ps: " + ', '.join(f"{ch} " + ' / '.join(f"{A[(ch, n)]['J'] - n:+.1e}" for n in (1, 2) if (ch, n) in A) for ch in CH['P']) + ")")
# --- lock series P (H) and C (H/2)
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
def series(src, sp, ch, n):
    F = {}
    for q in QS:
        rs = []
        for kt, v in KT[n]:
            nm = f"{ARM[ch]}_{sp}_{ch}_n{n}_L1_q{q}_{kt}"; p = os.path.join(O, f"P_{nm}.txt" if src == 'P' else f"C_{nm}.txt")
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
pr("=== H918p: L_start (pierwszy cykl) w A i P, |L_start - 1/2| <= 2e-5 (wodor 1S, 2S) ===")
okp = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        v = []
        for n in (1, 2):
            if (ch, n) in A: v.append(A[(ch, n)]['L0'] - 0.5)
            for q in QS:
                for kt, _ in KT[n]:
                    p = os.path.join(O, f"P_{ARM[ch]}_{sp}_{ch}_n{n}_L1_q{q}_{kt}.txt")
                    if os.path.exists(p): v.append(Lstart(p) - 0.5)
        okp[ch] = len(v) == 2 + 18 and max(abs(x) for x in v) <= 2e-5
        pr(f"  {sp} {ch:3s}: {len(v)} biegow" + (f", L_start - 1/2 od {min(v):+.2e} do {max(v):+.2e}" if v else '') + f" {'T' if okp[ch] else 'N'}")
pr("H918p: " + ', '.join(f"{c} {'T' if okp[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okp[c] for c in CH['H']) else 'NIE'}")
pr("=== H918a: |delta_n(A)| <= 0,25 ueV w 1S i 2S (917: +0,686 / +0,260) ===")
oka = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        if any((ch, n) not in A for n in (1, 2)): oka[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        oka[ch] = all(abs(A[(ch, n)]['dn']) <= 0.25 for n in (1, 2))
        pr(f"  {sp} {ch:3s}: 1S {A[(ch, 1)]['dn']:+.3f}, 2S {A[(ch, 2)]['dn']:+.3f} ueV (delta_ev {A[(ch, 1)]['de']:+.3f} / {A[(ch, 2)]['de']:+.3f}) {'T' if oka[ch] else 'N'}")
pr("H918a: " + ', '.join(f"{c} {'T' if oka[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(oka[c] for c in CH['H']) else 'NIE'}")
pr("=== granice blokady (Eev): R0 po k przy q 10 / 30 / 100, R00, s^2 D00_ev - F_cl; L_k, J - n przy k srodkowym ===")
DV = {}
for src, ns in (('P', (1, 2)), ('C', (1,))):
    for sp in ('H', 'P'):
        for ch in CH[sp]:
            for n in ns:
                R = SR[(src, ch, n)]
                if R is None: pr(f"  {src} {sp} {ch} ({n}, 1/2): brak / STOP"); continue
                c = comp(sp, ch, n, R['R00']); DV[(src, ch, n)] = MZ2E(c['d'] - c['Fc'])
                pr(f"  {src} {sp} {ch:3s} ({n}, 1/2): R0 " + ' / '.join(f"{R['F'][q]['R0']:+.6e}" for q in QS) + f" | R00 {R['R00']:+.8e} | s^2 D00_ev - F_cl {c['d'] - c['Fc']:+,.3f} MHz"
                   f" = {DV[(src, ch, n)]:+.3f} ueV | L_k - 1/2 " + ' / '.join(f"{R['F'][q]['rs'][1]['Lk'] - 0.5:+.2e}" for q in QS) + " | J - n "
                   + ' / '.join(f"{R['F'][q]['rs'][1]['Jt'] - n:+.1e}" for q in QS) + f" | trzymanie {'T' if R['held'] else 'N'}")
pr("=== H918s (GLOWNA S): |s^2 D00_ev - F_cl| <= 0,3 ueV w 1S i 2S przy H (916: 1S +0,95 / +1,22 / +1,22, 2S +0,13 / +0,17 / +0,17) ===")
oks = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        v = [DV.get(('P', ch, n)) for n in (1, 2)]; oks[ch] = all(x is not None and abs(x) <= 0.3 for x in v)
        pr(f"  {sp} {ch:3s}: 1S " + (f"{v[0]:+.3f}" if v[0] is not None else 'brak') + ", 2S " + (f"{v[1]:+.3f}" if v[1] is not None else 'brak') + f" ueV {'T' if oks[ch] else 'N'}")
pr("H918s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(oks[c] for c in CH['H']) else 'NIE'}")
pr("=== H918l (GLOWNA L): linia 1S-2S z granic przy H, |nu / nu_pom - 1| <= 1e-8; RAPORT: 1S przy H -> 0 (2 C - P), 2S przy H ===")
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
pr("H918l: " + ', '.join(f"{c} {'T' if okl.get(c) else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okl.get(c) for c in CH['H']) else 'NIE'}")
if 'F1' in LN and 'F0' in LN:
    dp = LN['F1']['H'] - LN['F0']['H']; okf = abs(dp + 1242.85) <= 1.0
    pr(f"=== H918f: F=1 - F=0 przy H {dp:+,.3f} MHz = {MZ2E(dp):+.4f} ueV (pomiar -1 242,85)" + (f"; przy H -> 0 {LN['F1']['H->0'] - LN['F0']['H->0']:+,.3f} MHz" if 'H->0' in LN['F1'] else '') + f" {'T' if okf else 'N'}")
    pr(f"H918f: {'TAK' if okf else 'NIE'}")
if 'oPs' in LN and 'pPs' in LN: pr(f"  Ps o-Ps - p-Ps przy H: {LN['oPs']['H'] - LN['pPs']['H']:+,.3f} MHz")
pr("=== H918n: |(s^2 D00_ev - F_cl)(1S, C H/2) - (1S, P H)| <= 0,1 ueV ===")
okn = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        x, y = DV.get(('C', ch, 1)), DV.get(('P', ch, 1))
        if x is None or y is None: okn[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        okn[ch] = abs(x - y) <= 0.1; pr(f"  {sp} {ch:3s}: H {y:+.3f}, H/2 {x:+.3f}, roznica {x - y:+.3f} ueV {'T' if okn[ch] else 'N'} | H -> 0 {2 * x - y:+.3f} ueV")
pr("H918n: " + ', '.join(f"{c} {'T' if okn[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okn[c] for c in CH['H']) else 'NIE'}")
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
