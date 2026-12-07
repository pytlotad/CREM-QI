# Audit 932: rules H932b, h, a + report (pre-registered in prereg932.txt).  Written after the start of the runs, before the results.
# R0(q 10) = k -> 0 limit of D (ana911 meas / serq, Eev column); dE(X) = s^2 (R0(X, H2) - R0(X, H)) in ueV.  Baseline H = archive 923, H2 = archive 929.
import os, math, tarfile, numpy as np
D932 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D932, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D932; __file__ = os.path.join(D, 'ana932.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load; TW = 2 * math.pi
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = eng('P', 'A'), eng('P', 'B'); s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6
PCH = ('pPs', 'oPs'); KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); ARMS = ('B', 'NR', 'NC', 'NP')
nmof = lambda ch, kt: f"P_P_P_{ch}_n1_L1_q10_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
f4 = lambda x, f='+.4f': 'brak' if x is None else format(x, f)
A923, A929 = {}, {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('P_P_P_') and '_n1_L1_q10_' in b and b.endswith('.txt'): A923[b[:-4]] = tf.extractfile(m).read()
for part in ('runs929_1.tar.xz', 'runs929_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-929', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('H2_P_P_P_') and '_n1_L1_q10_' in b and b.endswith('.txt'): A929[b[:-4]] = tf.extractfile(m).read()
def lines(arm, st, nm):
    if arm == 'B':
        if st == 'H': return A923[nm].decode().splitlines() if nm in A923 else None
        k = 'H2_' + nm; return A929[k].decode().splitlines() if k in A929 else None
    p = os.path.join(O, f"{arm}{'2' if st == 'H2' else ''}_{nm}.txt"); return open(p).read().splitlines() if os.path.exists(p) else None
pr("=== H932b: K (P_P_P_pPs_n1 q 10 k 1 przy H) = archiwum 923 bajtowo ===")
kn = nmof('pPs', 'k10'); kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and kn in A923 and open(kp, 'rb').read() == A923[kn]
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H932b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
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
pr("=== per bieg: J_p - n, p, y / p, Jr - 1/2, L - 1/2 ===")
for (a, st, ch, kt), r in RI.items():
    if r is None: pr(f"  {a:2s} {st:2s} {ch} {kt}: brak"); continue
    if r['short']: pr(f"  {a:2s} {st:2s} {ch} {kt}: {r['st']}"); continue
    pr(f"  {a:2s} {st:2s} {ch} {kt}: J_p - n {r['Jp']:+.3e} p {r['p']:+.4e} y/p {r['Jp'] / r['p']:+.4f} | Jr - 1/2 {r['Jr']:+.3e} L - 1/2 {r['L']:+.3e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H932h: 0 STOP w 36 biegach przelacznikow ===")
xs = [k for k in RI if k[0] != 'B']; bad = [k for k in xs if RI[k] is None or RI[k]['short'] or RI[k]['st']]
okh = len(xs) == 36 and not bad; pr(f"  biegi {len(xs)}, zle {bad if bad else 0}"); pr(f"H932h: {'TAK' if okh else 'NIE'}")
pr("=== R0(q 10) (k -> 0), E = s^2 R0 - F_cl [ueV], trzymanie; R = y0 / p0, Jr - 1/2, L - 1/2 (k -> 0) ===")
Fc = EB['F_n1_L1']
def klim(a, st, ch, key):
    rs = [RI.get((a, st, ch, kt)) for kt, _ in KT]
    if any(r is None or r['short'] for r in rs): return None
    return np.polyfit([v for _, v in KT], [r[key] for r in rs], 1)[1]
for a in ARMS:
    for ch in PCH:
        for st in ('H', 'H2'):
            q = SQ[(a, st, ch)]
            if q is None: pr(f"  {a:2s} {ch} {st:2s}: brak / STOP"); continue
            y0, p0 = klim(a, st, ch, 'Jp'), klim(a, st, ch, 'p')
            pr(f"  {a:2s} {ch} {st:2s}: R0 {q['R0']:+.6e} | E {UE(q['R0']) - Fc / HA_MHZ * HA_EV * 1e6:+.3f} ueV | trzymanie {'T' if q['held'] else 'N'} | R {f4(safe(lambda: y0 / p0))}"
               f" Jr {f4(klim(a, st, ch, 'Jr'), '+.3e')} L {f4(klim(a, st, ch, 'L'), '+.3e')}")
pr("=== H932a (GLOWNA A): dokladnie jeden przelacznik z |dE(X)| <= 0,3 |dE(baza)| i trzymaniem T przy H i H2 ===")
oka = {}
for ch in PCH:
    dE = {a: safe(lambda: UE(SQ[(a, 'H2', ch)]['R0'] - SQ[(a, 'H', ch)]['R0'])) for a in ARMS}; hit = []
    for a in ARMS[1:]:
        held = bool(safe(lambda: SQ[(a, 'H', ch)]['held'] and SQ[(a, 'H2', ch)]['held'])); r = safe(lambda: dE[a] / dE['B'])
        ok = dE[a] is not None and dE['B'] is not None and abs(dE[a]) <= 0.3 * abs(dE['B']) and held
        if ok: hit.append(a)
        pr(f"  {ch} {a}: dE {f4(dE[a])} ueV (baza {f4(dE['B'])}, stosunek {f4(r, '+.2f')}) trzymanie {'T' if held else 'N'} {'<-' if ok else ''}")
    oka[ch] = len(hit) == 1; pr(f"  {ch}: trafienia {hit if hit else 'brak'} -> {'T' if oka[ch] else 'N'}")
pr(f"H932a: " + ', '.join(f"{c} {'T' if oka[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(oka.values()) else 'NIE'}")
pr("=== RAPORT wodor: bez nowych biegow; linie z 929 (Z -2,36e-9 od Parthey 2011, F=0 -2,55e-8, F=1 -2,57e-8); o-Ps z 930 (+3,31e-7 od Fee 1993 przy H4) ===")
