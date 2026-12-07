# Audit 929: rules H929b, h, y, r, s, L, f + report (pre-registered in prereg929.txt).  Written after the start of the runs, before the results.
# Measures / limits from ../section-911/ana911.py (Eev column as in ana923); engine components ../section-912/out/p912_*.txt; reference H = archive 923.
import os, math, tarfile, numpy as np
D929 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D929, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D929; __file__ = os.path.join(D, 'ana929.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load; TW = 2 * math.pi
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
SPOF = {'Z': 'H', 'F0': 'H', 'F1': 'H', 'pPs': 'P', 'oPs': 'P'}; ALL = CH['H'] + CH['P']
nmof = lambda ch, n, q, kt: f"P_{ARM[ch]}_{SPOF[ch]}_{ch}_n{n}_L1_q{q}_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
# --- sources: H = archive 923 (P runs), H2 / H4 = out/runs
ARC = {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('P_') and b.endswith('.txt'): ARC[b[:-4]] = tf.extractfile(m).read()
def lines(src, nm):
    if src == 'H': return ARC[nm].decode().splitlines() if nm in ARC else None
    p = os.path.join(O, f"{src}_{nm}.txt"); return open(p).read().splitlines() if os.path.exists(p) else None
pr("=== H929b: K (linia P 923 1S Z q 10 k 1 przy H) = archiwum 923 bajtowo ===")
kn = 'P_Q_H_Z_n1_L1_q10_k10'; kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and kn in ARC and open(kp, 'rb').read() == ARC[kn]
pr(f"  K_{kn}: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H929b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def runinfo(ls, n):
    if ls is None: return None
    h, c, st = load(ls); k = len(c['t'])
    if k < 10: return dict(short=True, st=st or 'za malo cykli')
    i0 = int(0.8 * k); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW; t = lambda x: x[i0:].mean()
    return dict(short=False, st=st, Jp=t(c['J_tot'] - spin) - n, p=t(p), Jr=t(c['Jr']) - (n - 0.5), L=t(c['L']) - 0.5, H=h['H'], ncyc=k)
RI = {}
for src in ('H', 'H2', 'H4'):
    for ch in ALL:
        for q in QS:
            for kt, _ in KT[1]:
                r = runinfo(lines(src, nmof(ch, 1, q, kt)), 1)
                if r is not None: RI[(src, ch, q, kt)] = r
pr("=== per bieg 1S (srednie ostatnich 20 % cykli): J_p - n, p, y / p, Jr - 1/2, L - 1/2 ===")
for (src, ch, q, kt), r in sorted(RI.items(), key=lambda z: (('H', 'H2', 'H4').index(z[0][0]), ALL.index(z[0][1]), z[0][2], z[0][3])):
    if r['short']: pr(f"  {src:2s} {ch:3s} q{q:3d} {kt}: {r['st']}"); continue
    pr(f"  {src:2s} {ch:3s} q{q:3d} {kt}: J_p - n {r['Jp']:+.3e} p {r['p']:+.4e} y/p {r['Jp'] / r['p']:+.4f} | Jr - 1/2 {r['Jr']:+.3e} L - 1/2 {r['L']:+.3e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
def klim(src, ch, q, key):
    rs = [RI.get((src, ch, q, kt)) for kt, _ in KT[1]]
    if any(r is None or r['short'] for r in rs): return None
    return np.polyfit([v for _, v in KT[1]], [r[key] for r in rs], 1)[1]
def Rq(src, ch, q=10):
    y0, p0 = klim(src, ch, q, 'Jp'), klim(src, ch, q, 'p'); return None if y0 is None or not p0 else y0 / p0
def rule(lab, test, chs=CH['H']):
    ok = {}
    for ch in chs: ok[ch] = bool(safe(lambda: test(ch)))
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in chs) + f" -> {'TAK' if all(ok.values()) else 'NIE'}"); return ok
f4 = lambda x, f='+.4f': 'brak' if x is None else format(x, f)
# --- series (energies)
def series(src, ch, n):
    F = {}
    for q in QS:
        rs = []
        for kt, v in KT[n]:
            nm = nmof(ch, n, q, kt); ls = lines(src, nm); rs.append(meas(nm, ls, n, 0.5, v) if ls is not None else None)
        F[q] = serq(rs)
        if F[q] is None: return None
    r0 = F[10]['rs'][0]; return dict(F=F, R00=lim(F, 'R0'), held=all(F[q]['held'] for q in QS))
def comp(sp, ch, n, R00):
    k = f"n{n}_L1"; Fe, Fc = EA[sp]['F_' + k], EB[sp]['F_' + k]; u = EA[sp][U[ch] + '_' + k] if U[ch] else 0.0
    return dict(d=s2 * R00 * HA_MHZ, Fc=Fc, I=Fe + u - Fc)
SR = {}
for ch in ALL:
    SR[('H', ch, 1)] = safe(lambda: series('H', ch, 1)); SR[('H', ch, 2)] = safe(lambda: series('H', ch, 2)); SR[('H2', ch, 1)] = safe(lambda: series('H2', ch, 1))
pr("=== H929h: 0 STOP w biegach H2 / H4 (50); trzymanie 1S H2 przy q 10 / 30 / 100 ===")
bad = [k for k, r in RI.items() if k[0] in ('H2', 'H4') and (r['short'] or r['st'])]; nrun = sum(1 for k in RI if k[0] in ('H2', 'H4'))
pr(f"  biegi H2 / H4: {nrun}, STOP / za krotkie: {bad if bad else 0}")
for ch in ALL: pr(f"  {ch:3s}: trzymanie 1S H2 {'T' if SR[('H2', ch, 1)] and SR[('H2', ch, 1)]['held'] else 'N'}")
rule('H929h', lambda ch: nrun == 50 and not bad and SR[('H2', ch, 1)]['held'])
pr("=== H929y (GLOWNA Y): |R(H2)| <= 0,35 |R(H)|, R = y0 / p0 (1S, q 10, k -> 0) ===")
for ch in ALL:
    a, b = Rq('H', ch), Rq('H2', ch); pr(f"  {ch:3s}: R(H) {f4(a)} R(H2) {f4(b)} | H2 / H {f4(safe(lambda: b / a))} | y0 H / H2 {f4(klim('H', ch, 10, 'Jp'), '+.3e')} / {f4(klim('H2', ch, 10, 'Jp'), '+.3e')}")
rule('H929y', lambda ch: abs(Rq('H2', ch)) <= 0.35 * abs(Rq('H', ch)))
pr("=== H929r: |(Jr - 1/2) + (J_p - n)| (k -> 0, q 10, H2) <= 1e-5 ===")
for ch in ALL:
    for src in ('H', 'H2'):
        jr, jp = klim(src, ch, 10, 'Jr'), klim(src, ch, 10, 'Jp'); pr(f"  {ch:3s} {src:2s}: Jr - 1/2 {f4(jr, '+.3e')} J_p - n {f4(jp, '+.3e')} suma {f4(safe(lambda: jr + jp), '+.3e')}")
rule('H929r', lambda ch: abs(klim('H2', ch, 10, 'Jr') + klim('H2', ch, 10, 'Jp')) <= 1e-5)
# --- energies
E = {}
for (src, ch, n), R in SR.items():
    if R is not None: c = comp(SPOF[ch], ch, n, R['R00']); E[(src, ch, n)] = MZ2E(c['d'] - c['Fc'])
pr("=== granice blokady: R0 po k przy q 10 / 30 / 100, R00, s^2 D00_ev - F_cl [ueV] ===")
for (src, ch, n), R in sorted(SR.items(), key=lambda z: (z[0][2], ALL.index(z[0][1]), z[0][0])):
    if R is None: pr(f"  {src:2s} {ch:3s} ({n}, 1/2): brak"); continue
    pr(f"  {src:2s} {ch:3s} ({n}, 1/2): R0 " + ' / '.join(f"{R['F'][q]['R0']:+.6e}" for q in QS) + f" | R00 {R['R00']:+.8e} | E {E[(src, ch, n)]:+.3f} ueV | trzymanie {'T' if R['held'] else 'N'}")
pr("=== H929s (GLOWNA S): |E1S(H2) - E1S(H)| <= 0,1 ueV ===")
for ch in ALL: pr(f"  {ch:3s}: E1S H {f4(E.get(('H', ch, 1)), '+.3f')} H2 {f4(E.get(('H2', ch, 1)), '+.3f')} roznica {f4(safe(lambda: E[('H2', ch, 1)] - E[('H', ch, 1)]), '+.3f')} ueV")
rule('H929s', lambda ch: abs(E[('H2', ch, 1)] - E[('H', ch, 1)]) <= 0.1)
# --- per-run energy at q 10 k 1 (H / H2 / H4) and convergence order
def erun(src, ch):
    nm = nmof(ch, 1, 10, 'k10'); ls = lines(src, nm)
    if ls is None: return None
    r = meas(nm, ls, 1, 0.5, 1.0)
    if 'D' not in r: return None
    c = comp(SPOF[ch], ch, 1, r['D']); return MZ2E(c['d'] - c['Fc'])
def order(x1, x2, x4):
    try:
        o = math.log2(abs(x1 - x2) / abs(x2 - x4)); return o, x4 + (x4 - x2) / (2 ** o - 1)
    except Exception: return None, None
pr("=== RAPORT: bieg q 10 k 1 przy H / H2 / H4: y / p, Jr - 1/2, energia biegu; rzad zbieznosci i szacunek H -> 0 (Richardson) ===")
ORD = {}
for ch in ALL:
    rr = [RI.get((s, ch, 10, 'k10')) for s in ('H', 'H2', 'H4')]
    if any(r is None or r['short'] for r in rr): pr(f"  {ch:3s}: brak"); continue
    yp = [r['Jp'] / r['p'] for r in rr]; jr = [r['Jr'] for r in rr]; en = [erun(s, ch) for s in ('H', 'H2', 'H4')]
    oy, y0 = order(*yp); oj, j0 = order(*jr); oe, e0 = order(*en) if None not in en else (None, None); ORD[ch] = oe
    pr(f"  {ch:3s}: y/p {yp[0]:+.4f} / {yp[1]:+.4f} / {yp[2]:+.4f} (rzad {f4(oy, '.2f')}, H->0 {f4(y0)}) | Jr - 1/2 {jr[0]:+.3e} / {jr[1]:+.3e} / {jr[2]:+.3e} (rzad {f4(oj, '.2f')}, H->0 {f4(j0, '+.3e')})"
       f" | E biegu " + ' / '.join(f4(x, '+.3f') for x in en) + f" ueV (rzad {f4(oe, '.2f')}, H->0 {f4(e0, '+.3f')})")
# --- lines
pr("=== H929L (GLOWNA L): linia 1S-2S z 1S przy H2 (2S przy H), |nu / nu_pom - 1| <= 1e-8; RAPORT: przy H (923) i szacunek H -> 0 (rzad z biegu q 10 k 1) ===")
LN = {}; okl = {}
for ch in ALL:
    sp = SPOF[ch]; B = EA[sp]['binding_MHz']; m = MEAS[ch]
    if SR[('H', ch, 2)] is None: pr(f"  {ch}: brak 2S"); continue
    b = comp(sp, ch, 2, SR[('H', ch, 2)]['R00']); out = {}
    for src in ('H', 'H2'):
        if SR[(src, ch, 1)] is not None: a = comp(sp, ch, 1, SR[(src, ch, 1)]['R00']); out[src] = 0.75 * B + (b['d'] + b['I']) - (a['d'] + a['I'])
    if 'H' in out and 'H2' in out and ORD.get(ch) is not None and ORD[ch] > 0: out['H->0~'] = out['H2'] + (out['H2'] - out['H']) / (2 ** ORD[ch] - 1)
    LN[ch] = out
    for lab, v in out.items():
        s = f"  {sp} {ch:3s} 1S {lab:6s}: {v:,.3f} MHz = {2.99792458e11 / v:.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV"
        if m: s += f"; wobec pomiaru {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.3f} ueV"
        if lab == 'H2' and sp == 'H': okl[ch] = abs(v - m) <= 1e-8 * m; s += f" {'T' if okl[ch] else 'N'}"
        pr(s)
pr("H929L: " + ', '.join(f"{c} {'T' if okl.get(c) else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okl.get(c) for c in CH['H']) else 'NIE'}")
dp = safe(lambda: LN['F1']['H2'] - LN['F0']['H2'])
if dp is not None:
    okf = abs(dp + 1242.85) <= 1.0; pr(f"=== H929f: F=1 - F=0 przy H2 {dp:+,.3f} MHz = {MZ2E(dp):+.4f} ueV (pomiar -1 242,85) {'T' if okf else 'N'}"); pr(f"H929f: {'TAK' if okf else 'NIE'}")
else: pr("H929f: NIE (brak)")
dps = safe(lambda: LN['oPs']['H2'] - LN['pPs']['H2'])
if dps is not None: pr(f"  Ps o-Ps - p-Ps przy H2: {dps:+,.3f} MHz")
