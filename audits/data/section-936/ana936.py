# Audit 936: rules H936b, h, d, w + report (pre-registered in prereg936.txt).  Written after the start of the runs, before the results.
# Arms: B (baseline), C (control PEVT 1, k 1 at H), P (PEVT 1 MAST 1, Ps at H and H2), W (PEVT 1 MAST 1, hydrogen at H; baseline hydrogen H from archive 923).
# R0(q 10) = k -> 0 limit of D (ana911 meas / serq, Eev column); dE(X) = s^2 (R0(X, H2) - R0(X, H)) in ueV.  Baseline H = archive 923, H2 = archive 929.
import os, math, tarfile, numpy as np
D936 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D936, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D936; __file__ = os.path.join(D, 'ana936.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load; TW = 2 * math.pi
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = eng('P', 'A'), eng('P', 'B'); s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6
PCH = ('pPs', 'oPs'); HCH = (('Z', 'P_Q_H_Z'), ('F0', 'P_F_H_F0'), ('F1', 'P_F_H_F1')); KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); ARMS = ('B', 'P')
nmof = lambda ch, kt: (dict(HCH)[ch] if ch in dict(HCH) else f"P_P_P_{ch}") + f"_n1_L1_q10_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
f4 = lambda x, f='+.4f': 'brak' if x is None else format(x, f)
A923, A929 = {}, {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if (b.startswith('P_P_P_') or b.startswith('P_Q_H_') or b.startswith('P_F_H_')) and '_n1_L1_q10_' in b and b.endswith('.txt'): A923[b[:-4]] = tf.extractfile(m).read()
for part in ('runs929_1.tar.xz', 'runs929_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-929', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('H2_P_P_P_') and '_n1_L1_q10_' in b and b.endswith('.txt'): A929[b[:-4]] = tf.extractfile(m).read()
def lines(arm, st, nm):
    if arm == 'B':
        if st == 'H': return A923[nm].decode().splitlines() if nm in A923 else None
        k = 'H2_' + nm; return A929[k].decode().splitlines() if k in A929 else None
    p = os.path.join(O, f"{'W' if nm.startswith('P_Q_') or nm.startswith('P_F_') else arm}{'2' if st == 'H2' else ''}_{nm}.txt"); return open(p).read().splitlines() if os.path.exists(p) else None
pr("=== H936b: K (P_P_P_pPs_n1 q 10 k 1 przy H, bez PEVT i MAST) = archiwum 923 bajtowo ===")
kn = nmof('pPs', 'k10'); kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and kn in A923 and open(kp, 'rb').read() == A923[kn]
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H936b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def runinfo(ls):
    if ls is None: return None
    h, c, st = load(ls); k = len(c['t'])
    if k < 10: return dict(short=True, st=st or 'za malo cykli')
    i0 = int(0.8 * k); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW; t = lambda x: x[i0:].mean()
    return dict(short=False, st=st, Jp=t(c['J_tot'] - spin) - 1, p=t(p), Jr=t(c['Jr']) - 0.5, L=t(c['L']) - 0.5, ncyc=k)
RI, SQ = {}, {}
for a in ARMS:
    for st in ('H', 'H2'):
        for ch in PCH:
            rs = []
            for kt, v in KT:
                ls = lines(a, st, nmof(ch, kt)); RI[(a, st, ch, kt)] = runinfo(ls); rs.append(meas(nmof(ch, kt), ls, 1, 0.5, v) if ls is not None else None)
            SQ[(a, st, ch)] = safe(lambda: serq(rs))
for a in ARMS:
    for ch, _ in HCH:
        rs = []
        for kt, v in KT:
            ls = lines(a, 'H', nmof(ch, kt)); RI[(a, 'H', ch, kt)] = runinfo(ls); rs.append(meas(nmof(ch, kt), ls, 1, 0.5, v) if ls is not None else None)
        SQ[(a, 'H', ch)] = safe(lambda: serq(rs))
pr("=== H936c: kontrola C (PEVT 1 bez MAST, k 1 przy H) wobec biegu bazy z archiwum 923: |E_run| roznica <= 0,02 ueV ===")
okc = {}
for ch in PCH + tuple(c for c, _ in HCH):
    nm = nmof(ch, 'k10'); pc = os.path.join(O, f"C_{nm}.txt"); lb = lines('B', 'H', nm)
    rc = safe(lambda: meas(nm, open(pc).read().splitlines(), 1, 0.5, 1.0)); rb = safe(lambda: meas(nm, lb, 1, 0.5, 1.0))
    d = safe(lambda: UE(rc['D'] - rb['D'])); okc[ch] = d is not None and abs(d) <= 0.02
    pr(f"  {ch}: E_run(C) - E_run(baza) {f4(d)} ueV -> {'T' if okc[ch] else 'N'}")
pr(f"H936c: {'TAK' if all(okc.values()) else 'NIE'} ({sum(okc.values())} / {len(okc)})")
pr("=== per bieg: J_p - n, p, y / p, Jr - 1/2, L - 1/2 ===")
for (a, st, ch, kt), r in RI.items():
    if r is None: pr(f"  {a:2s} {st:2s} {ch} {kt}: brak"); continue
    if r['short']: pr(f"  {a:2s} {st:2s} {ch} {kt}: {r['st']}"); continue
    pr(f"  {a:2s} {st:2s} {ch} {kt}: J_p - n {r['Jp']:+.3e} p {r['p']:+.4e} y/p {r['Jp'] / r['p']:+.4f} | Jr - 1/2 {r['Jr']:+.3e} L - 1/2 {r['L']:+.3e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H936h: 0 STOP i trzymanie T w 21 biegach P / W (PEVT 1 MAST 1); NLATE / NSHORT <= 1 % ===")
xs = [k for k in RI if k[0] != 'B']; bad = [k for k in xs if RI[k] is None or RI[k]['short'] or RI[k]['st']]
NS = {}
for k in xs:
    ls = lines(k[0], k[1], nmof(k[2], k[3])) or []; m = [l.split() for l in ls if l.startswith('# 935 NSHORT')]; NS[k] = (int(m[0][3]), int(m[0][5])) if m else None
for k in xs: pr(f"  {k}: NSHORT / NLATE {NS[k] if NS[k] else 'brak'}")
nl = [k for k in xs if NS[k] is None or NS[k][1] > 0.01 * max(NS[k][0], 1)]; pr(f"  NLATE > 1 % NSHORT lub brak: {nl if nl else 0}")
hl = [k for k in SQ if k[0] != 'B' and not (SQ[k] and SQ[k]['held'])]; okh0 = not nl; okh = len(xs) == 21 and not bad and not hl and okh0; pr(f"  serie bez trzymania {hl if hl else 0}"); pr(f"  biegi {len(xs)}, zle {bad if bad else 0}"); pr(f"H936h: {'TAK' if okh else 'NIE'}")
pr("=== R0(q 10) (k -> 0), E = s^2 R0 - F_cl [ueV] (wodor: s^2 R0 bez F_cl, tylko roznice), trzymanie; R = y0 / p0, Jr - 1/2, L - 1/2 (k -> 0) ===")
Fc = EB['F_n1_L1']
def klim(a, st, ch, key):
    rs = [RI.get((a, st, ch, kt)) for kt, _ in KT]
    if any(r is None or r['short'] for r in rs): return None
    return np.polyfit([v for _, v in KT], [r[key] for r in rs], 1)[1]
for a in ARMS:
    for ch in PCH + tuple(c for c, _ in HCH):
        for st in (('H', 'H2') if ch in PCH else ('H',)):
            q = SQ[(a, st, ch)]
            if q is None: pr(f"  {a:2s} {ch} {st:2s}: brak / STOP"); continue
            y0, p0 = klim(a, st, ch, 'Jp'), klim(a, st, ch, 'p')
            pr(f"  {a:2s} {ch} {st:2s}: R0 {q['R0']:+.6e} | E {UE(q['R0']) - (Fc / HA_MHZ * HA_EV * 1e6 if ch in PCH else 0):+.3f} ueV | trzymanie {'T' if q['held'] else 'N'} | R {f4(safe(lambda: y0 / p0))}"
               f" Jr {f4(klim(a, st, ch, 'Jr'), '+.3e')} L {f4(klim(a, st, ch, 'L'), '+.3e')}")
pr("=== H936m (GLOWNA M): |dE(P)| <= 0,3 |dE(baza)| w obu kanalach Ps; przesuniecie poziomu E(P) - E(baza) przy H / H2 ===")
okm = {}
for ch in PCH:
    dE = {a: safe(lambda: UE(SQ[(a, 'H2', ch)]['R0'] - SQ[(a, 'H', ch)]['R0'])) for a in ARMS}; r = safe(lambda: dE['P'] / dE['B'])
    sh = [safe(lambda: UE(SQ[('P', st, ch)]['R0'] - SQ[('B', st, ch)]['R0'])) for st in ('H', 'H2')]
    okm[ch] = dE['P'] is not None and dE['B'] is not None and abs(dE['P']) <= 0.3 * abs(dE['B'])
    pr(f"  {ch}: dE(P) {f4(dE['P'])} ueV, dE(baza) {f4(dE['B'])} ueV, stosunek {f4(r, '+.3f')} | P - baza przy H / H2 {f4(sh[0])} / {f4(sh[1])} ueV -> {'T' if okm[ch] else 'N'}")
__M = ', '.join(f"{c} {'T' if okm[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(okm.values()) else 'NIE'}"
pr("=== H936w: wodor |E(P, H) - E(baza, H)| <= 0,05 ueV (Z / F=0 / F=1 osobno) ===")
okw = {}
for ch, _ in HCH:
    d = safe(lambda: UE(SQ[('P', 'H', ch)]['R0'] - SQ[('B', 'H', ch)]['R0'])); okw[ch] = d is not None and abs(d) <= 0.05
    pr(f"  {ch}: E(P) - E(baza) {f4(d)} ueV -> {'T' if okw[ch] else 'N'}")
pr(f"H936w: " + ', '.join(f"{c} {'T' if okw[c] else 'N'}" for c, _ in HCH) + f" -> {'TAK' if all(okw.values()) else 'NIE'}")
okw_all = all(okw.values()); okc_all = all(okc.values())
pr(f"H936m (GLOWNA M): {__M}" + ('' if okc_all and okw_all else f" -- NIEROZSTRZYGNIETY wg preregu (c {'TAK' if okc_all else 'NIE'}, w {'TAK' if okw_all else 'NIE'})"))
