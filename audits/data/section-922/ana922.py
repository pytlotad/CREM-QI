# Audit 922: rules H922b, i, h, x, l, j, s, L, f + report (pre-registered in prereg922.txt); adapted from ../section-920/ana920.py before the results.  Measures / limits from ../section-911/ana911.py with the
# Eev column (as 916-918); engine components from ../section-912/out/p912_*.txt; K controls and 919 torques from ../section-919/runs/runs919.tar.xz.
import os, math, tarfile, numpy as np
D922 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D922, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D922; __file__ = os.path.join(D, 'ana922.py')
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
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
nmof = lambda sp, ch, n, q, kt: f"{ARM[ch]}_{sp}_{ch}_n{n}_L1_q{q}_{kt}"
# --- H922b: K (CHIR 0) = archive 921 P runs
pr("=== H922b: kontrola K (CHIR 0) = archiwum 921 bajtowo ===")
NK = {f"P_{nmof(sp, ch, 1, 10, 'k10')}" for sp in ('H', 'P') for ch in CH[sp]}; ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-921', 'runs', 'runs921.tar.xz'), 'r|xz') as tf:
    for m in tf:
        nm = os.path.basename(m.name)[:-4]
        if nm in NK and m.name.endswith(".txt"): ARC[nm] = tf.extractfile(m).read()
nb = 0
for nm in sorted(NK):
    p = os.path.join(O, f"K_{nm}.txt"); g = os.path.exists(p) and nm in ARC and open(p, 'rb').read() == ARC[nm]; nb += g; pr(f"  K_{nm}: {'IDENT' if g else 'ROZNE / brak'}")
pr(f"H922b: {'TAK' if nb == 5 else 'NIE'} ({nb} / 5)")
# --- per-run (P runs)
def runinfo(lines, n):
    h, c, st = load(lines); k = len(c['t'])
    if k < 10: return None
    i0 = int(0.8 * k); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW; Jp = c['J_tot'] - spin
    t = lambda x: x[i0:].mean()
    return dict(st=st, Jp=t(Jp) - n, Jt=t(c['J_tot']) - n, L=t(c['L']) - 0.5, p=t(p), yps=t(c['dps'] / (1 + p)) - n, xch=t(c['dpr']) - np.round(t(c['dpr'])),
                thch=t(c['thch']), Nps=t(c['Nps']), Nch=t(c['Nch']), Ic=t(c['Ic']), Ir0=t(c['Ir0']), Cb=t(c['Cb']), Wc=t(c['Wc']))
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
    pr(f"  {sp} {ch:3s} n{n} q{q:3d} {kt}: J_p - n {r['Jp']:+.2e} J_tot - n {r['Jt']:+.2e} L - 1/2 {r['L']:+.2e} p {r['p']:+.2e} | y_psi {r['yps']:+.2e} x_chi {r['xch']:+.2e}"
       f" thch {r['thch']:+.4f} | Nps {r['Nps']:+.3e} Nch {r['Nch']:+.3e} | Ir0 {r['Ir0']:+.3e} Ic {r['Ic']:+.3e} Cb {r['Cb']:+.3e} Wc {r['Wc']:+.1e} {r['st'] or ''}")
def hrule(lab, fn, ns=(1,), keys=None):
    ok = {}
    for ch in CH['H']:
        v = [fn(r) for (sp, c_, n, q, kt), r in RI.items() if sp == 'H' and c_ == ch and n in ns and r is not None and (keys is None or kt in keys)]
        need = 9 * len(ns) if keys is None else 3 * len(ns); ok[ch] = len(v) == need and all(v)
        pr(f"  {ch:3s}: {sum(v)} / {len(v)} {'T' if ok[ch] else 'N'}")
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(ok.values()) else 'NIE'}"); return ok
def rng(key):
    for ch in CH['H']:
        v = [RI[('H', ch, 1, q, kt)][key] for q in QS for kt, _ in KT[1] if RI.get(('H', ch, 1, q, kt))]; pr(f"  {ch:3s}: {key} od {min(v):+.2e} do {max(v):+.2e}")
pr("=== H922i: |Ic| <= 0,02 |Ir0| w 1S k 1 przy q 10 / 30 / 100 ===")
for ch in CH['H']: pr(f"  {ch:3s}: " + '; '.join(f"q{q} Ic {RI[('H', ch, 1, q, 'k10')]['Ic']:+.2e} Ir0 {RI[('H', ch, 1, q, 'k10')]['Ir0']:+.2e}" for q in QS if RI.get(('H', ch, 1, q, 'k10'))))
hrule('H922i', lambda r: abs(r['Ic']) <= 0.02 * abs(r['Ir0']), keys=('k10',))
pr("=== H922x: |x_chi| <= 2e-5 w 1S (9 biegow P) ==="); rng('xch'); hrule('H922x', lambda r: abs(r['xch']) <= 2e-5)
pr("=== H922l: |L - 1/2| <= 5e-5 w 1S (9 biegow P) ==="); rng('L'); hrule('H922l', lambda r: abs(r['L']) <= 5e-5)
pr("=== H922j: |J_p - n| <= 2e-5 w 1S (9 biegow P) ==="); rng('Jp'); hrule('H922j', lambda r: abs(r['Jp']) <= 2e-5)
# --- lock series P (H)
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
SR = {(ch, n): series('P', sp, ch, n) for sp in ('H', 'P') for ch in CH[sp] for n in (1, 2)}
pr("=== H922h: 0 STOP i trzymanie (jak 911) w 1S i 2S przy wszystkich q ===")
okh = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        nst = sum(1 for (s_, c_, n, q, kt), r in RI.items() if s_ == sp and c_ == ch and (r is None or r['st']))
        hs = [SR[(ch, n)] is not None and SR[(ch, n)]['held'] for n in (1, 2)]; okh[ch] = nst == 0 and all(hs)
        pr(f"  {sp} {ch:3s}: STOP / za krotkie {nst}, trzymanie 1S {'T' if hs[0] else 'N'} 2S {'T' if hs[1] else 'N'} -> {'T' if okh[ch] else 'N'}")
pr("H922h: " + ', '.join(f"{c} {'T' if okh[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okh[c] for c in CH['H']) else 'NIE'}")
pr("=== granice blokady (Eev): R0 po k przy q 10 / 30 / 100, R00, s^2 D00_ev - F_cl; L_k, J_tot - n przy k srodkowym ===")
DV = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n in (1, 2):
            R = SR[(ch, n)]
            if R is None: pr(f"  P {sp} {ch} ({n}, 1/2): brak / STOP"); continue
            c = comp(sp, ch, n, R['R00']); DV[(ch, n)] = MZ2E(c['d'] - c['Fc'])
            pr(f"  P {sp} {ch:3s} ({n}, 1/2): R0 " + ' / '.join(f"{R['F'][q]['R0']:+.6e}" for q in QS) + f" | R00 {R['R00']:+.8e} | s^2 D00_ev - F_cl {c['d'] - c['Fc']:+,.3f} MHz"
               f" = {DV[(ch, n)]:+.3f} ueV | L_k - 1/2 " + ' / '.join(f"{R['F'][q]['rs'][1]['Lk'] - 0.5:+.2e}" for q in QS) + " | J_tot - n "
               + ' / '.join(f"{R['F'][q]['rs'][1]['Jt'] - n:+.1e}" for q in QS) + f" | trzymanie {'T' if R['held'] else 'N'}")
pr("=== H922s (GLOWNA S): |s^2 D00_ev - F_cl| <= 0,3 ueV w 1S i 2S przy H (920: 1S +0,652 / +0,923 / +0,925, 2S +0,021 / +0,057 / +0,047) ===")
oks = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        v = [DV.get((ch, n)) for n in (1, 2)]; oks[ch] = all(x is not None and abs(x) <= 0.3 for x in v)
        pr(f"  {sp} {ch:3s}: 1S " + (f"{v[0]:+.3f}" if v[0] is not None else 'brak') + ", 2S " + (f"{v[1]:+.3f}" if v[1] is not None else 'brak') + f" ueV {'T' if oks[ch] else 'N'}")
pr("H922s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(oks[c] for c in CH['H']) else 'NIE'}")
# step shift of 1S from 920 (H -> 0 minus H, ueV), report only
ST = {}
import re
for l in open(os.path.join(D, '..', 'section-920', 'out', 'ana920.txt')):
    m_ = re.match(r'\s+[HP] (\w+)\s*: H ([+-][\d.]+), H/2 .*H -> 0 ([+-][\d.]+) ueV', l)
    if m_: ST[m_.group(1)] = float(m_.group(3)) - float(m_.group(2))
pr("=== H922L (GLOWNA L): linia 1S-2S z granic przy H, |nu / nu_pom - 1| <= 1e-8; RAPORT: szacunek 1S przy H -> 0 z przesuniecia kroku 920 ===")
okl = {}; LN = {}
for sp in ('H', 'P'):
    B = EA[sp]['binding_MHz']
    for ch in CH[sp]:
        if SR[(ch, 1)] is None or SR[(ch, 2)] is None: okl[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        b = comp(sp, ch, 2, SR[(ch, 2)]['R00']); a = comp(sp, ch, 1, SR[(ch, 1)]['R00']); m = MEAS[ch]
        nu = 0.75 * B + (b['d'] + b['I']) - (a['d'] + a['I']); out = {'H': nu}
        if ch in ST: out['H->0~'] = nu - ST[ch] / (HA_EV * 1e6) * HA_MHZ
        LN[ch] = out
        for lab, v in out.items():
            s = f"  {sp} {ch:3s} 1S {lab:6s}: {v:,.3f} MHz = {2.99792458e11 / v:.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV"
            if m: s += f"; wobec pomiaru {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.3f} ueV"
            if lab == 'H' and sp == 'H': okl[ch] = abs(v - m) <= 1e-8 * m; s += f" {'T' if okl[ch] else 'N'}"
            pr(s)
pr("H922L: " + ', '.join(f"{c} {'T' if okl.get(c) else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okl.get(c) for c in CH['H']) else 'NIE'}")
if 'F1' in LN and 'F0' in LN:
    dp = LN['F1']['H'] - LN['F0']['H']; okf = abs(dp + 1242.85) <= 1.0
    pr(f"=== H922f: F=1 - F=0 przy H {dp:+,.3f} MHz = {MZ2E(dp):+.4f} ueV (pomiar -1 242,85) {'T' if okf else 'N'}"); pr(f"H922f: {'TAK' if okf else 'NIE'}")
if 'oPs' in LN and 'pPs' in LN: pr(f"  Ps o-Ps - p-Ps przy H: {LN['oPs']['H'] - LN['pPs']['H']:+,.3f} MHz")
pr("=== RAPORT: rozklad granic (po kappa -> 0) na polozenie [R_ref(J, L) - R_ref(n, 1/2)] i energie [D - R_ref(J, L)], q -> 0 liniowo [ueV] ===")
def k0(f, fn): return np.polyfit([r['k'] for r in f['rs']], [fn(r) for r in f['rs']], 1)[1]
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n in (1, 2):
            R = SR[(ch, n)]
            if R is None: continue
            Rn = lambda r: Rref(r['mu'], r['M'], r['C'], float(n), 0.5)
            pos = [k0(R['F'][q], lambda r: (Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rn(r)) * M2E) for q in QS]
            ene = [k0(R['F'][q], lambda r: (r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk'])) * M2E) for q in QS]
            pr(f"  P {sp} {ch:3s} ({n}, 1/2): polozenie q 10/30/100 " + ' / '.join(f"{x:+.3f}" for x in pos) + f" (q->0 {np.polyfit(QS, pos, 1)[1]:+.3f}) | energia "
               + ' / '.join(f"{x:+.3f}" for x in ene) + f" (q->0 {np.polyfit(QS, ene, 1)[1]:+.3f})")
