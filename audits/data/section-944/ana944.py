# Audit 944: rules H944b, h, v, c + report (pre-registered in prereg944.txt).  Written after the start of the runs, before the results.
# q 10.  Parts as 942 / 943: c = E - a - b (linear k -> 0), K = -(c(CANON 0) - c(base)) at the same step; h -> 0 exactly through H / H2 / H4 with
# X0 + b h^2 + c h^3; Ps K0 = K(H2) + (K(H2) - K(H)) / 3; e_Ps(n) = c_Ps(0) / |K_Ps(0)| (mean of p-Ps and o-Ps).
import os, math, tarfile, numpy as np
D944 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D944, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D944; __file__ = os.path.join(D, 'ana944.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; E2MZ = lambda x: x / (HA_EV * 1e6) * HA_MHZ
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA = eng('H', 'A'); EB = {'H': eng('H', 'B'), 'P': eng('P', 'B')}; s2 = (137.0 / EA['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6
PCH = ('pPs', 'oPs'); HCH = ('Z', 'F0', 'F1'); KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
PRE = {'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs', 'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1'}
nmof = lambda ch, n, kt: f"{PRE[ch]}_n{n}_L1_q10_{kt}"
# (canon, step) -> {name: bytes};  canon 1 base, 0 CANON 0;  step 'H', 'H2', 'H4'
AR = {}
SRC = [('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), {'': (1, 'H')}),
       ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz'), {'H2_': (1, 'H2'), 'H4_': (1, 'H4')}),
       ('930', ('runs930.tar.xz',), {'P4_': (1, 'H4'), 'S2_': (1, 'H2'), 'S4_': (1, 'H4')}),
       ('942', ('runs942.tar.xz',), {'NC_': (0, 'H')}),
       ('943', ('runs943.tar.xz',), {'P2_': (0, 'H2'), 'HN_': (0, 'H')})]
for sec, parts, pfx in SRC:
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if not (b.endswith('.txt') and '_q10_' in b): continue
                for p, key in pfx.items():
                    rest = b[len(p):-4]
                    if b.startswith(p) and rest.split('_n')[0] in PRE.values(): AR.setdefault(key, {})[rest] = tf.extractfile(m).read()
NEW = {'B2_': (1, 'H2'), 'B4_': (1, 'H4'), 'N2_': (0, 'H2'), 'N4_': (0, 'H4')}
if os.path.isdir(O):
    for f in sorted(os.listdir(O)):
        for p, key in NEW.items():
            if f.startswith(p) and f.endswith('.txt'): AR.setdefault(key, {})[f[len(p):-4]] = open(os.path.join(O, f), 'rb').read()
pr("=== H944b: K (wodor Z 1S q 10 k 1 przy H4) = archiwum 929 H4_ bajtowo ===")
kn = nmof('Z', 1, 'k10'); kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and open(kp, 'rb').read() == AR.get((1, 'H4'), {}).get(kn)
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H944b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
RS = {}
for (cn, st), dd in AR.items():
    for ch in PCH + HCH:
        for n in (1, 2):
            for kt, v in KT[n]:
                b = dd.get(nmof(ch, n, kt))
                if b is None: continue
                r = meas('x', b.decode().splitlines(), n, 0.5, v)
                if 'Ek' in r: r['pos'] = Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rref(r['mu'], r['M'], r['C'], n, 0.5); r['held'] = held(r)
                RS[(cn, st, ch, n, kt)] = r
pr("=== per bieg (wodor, nowe kroki): s^2 D - F_cl, s^2 pos, J_tot - n, L - 1/2, trzymanie ===")
for k in sorted(RS):
    cn, st, ch, n, kt = k; r = RS[k]
    if ch in PCH or st == 'H': continue
    if 'Ek' not in r: pr(f"  C{cn} {st:2s} {ch:2s} {n}S {kt}: za malo cykli {r['st'] or ''}"); continue
    pr(f"  C{cn} {st:2s} {ch:2s} {n}S {kt}: D {UE(r['D']) - MZ2E(EB['H'][f'F_n{n}_L1']):+.4f} pos {UE(r['pos']):+.4f} | J_tot - n {r['Jt'] - n:+.3e} L - 1/2 {r['Lk'] - 0.5:+.3e} | cykle {r['ncyc']} | trzymanie {'T' if r['held'] else 'N'}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H944h: 0 STOP i trzymanie w 60 nowych biegach ===")
newk = [(cn, st, nm) for p, (cn, st) in NEW.items() for nm in AR.get((cn, st), {}) if os.path.exists(os.path.join(O, f"{p}{nm}.txt"))]
bad = []
for cn, st, nm in newk:
    ch = [c for c, p in PRE.items() if nm.startswith(p + '_')][0]; n = int(nm.split('_n')[1][0]); kt = nm.split('_')[-1]; r = RS.get((cn, st, ch, n, kt))
    if r is None or 'Ek' not in r or r['st'] or not r['held']: bad.append(nm if r is None else (cn, st, nm))
okh = len(newk) == 60 and not bad; pr(f"  biegi {len(newk)}, zle {bad if bad else 0}"); pr(f"H944h: {'TAK' if okh else 'NIE'}")
def parts(cn, st, ch, n):
    rs = [RS.get((cn, st, ch, n, kt)) for kt, _ in KT[n]]
    if any(r is None or 'Ek' not in r for r in rs): return None
    sp = 'P' if ch in PCH else 'H'; k = [v for _, v in KT[n]]; R0 = np.polyfit(k, [r['D'] for r in rs], 1)[1]; P0 = np.polyfit(k, [r['pos'] for r in rs], 1)[1]; r = rs[0]
    Fc = MZ2E(EB[sp][f'F_n{n}_L1']); E = UE(R0) - Fc; aa = UE(Rref(r['mu'], r['M'], r['C'], n, 0.5)) - Fc; b = UE(P0)
    return dict(E=E, a=aa, b=b, c=E - aa - b)
STS = ('H', 'H2', 'H4')
C = {(cn, st, ch, n): (lambda p: None if p is None else p['c'])(parts(cn, st, ch, n)) for cn in (0, 1) for st in STS for ch in PCH + HCH for n in (1, 2)}
Kx = {(st, ch, n): (None if C[(0, st, ch, n)] is None or C[(1, st, ch, n)] is None else -(C[(0, st, ch, n)] - C[(1, st, ch, n)])) for st in STS for ch in PCH + HCH for n in (1, 2)}
def h0(x):
    if None in x: return None
    A = np.array([[1, h * h, h ** 3] for h in (1.0, 0.5, 0.25)]); return float(np.linalg.solve(A, np.array(x))[0])
f = lambda x, fm='+.5f': 'brak' if x is None else format(x, fm)
pr("=== c baza, K przy H / H2 / H4 i h -> 0 [ueV] ===")
R = {}
for ch in PCH + HCH:
    for n in (1, 2):
        cx = [C[(1, st, ch, n)] for st in STS]; kx = [Kx[(st, ch, n)] for st in STS]
        c0 = h0(cx)
        if ch in PCH: k0 = None if kx[0] is None or kx[1] is None else kx[1] + (kx[1] - kx[0]) / 3
        else: k0 = h0(kx)
        R[(ch, n)] = dict(cx=cx, kx=kx, c0=c0, k0=k0)
        pr(f"  {ch:3s} {n}S: c " + ' / '.join(f(x) for x in cx) + f" -> {f(c0)} | K " + ' / '.join(f(x) for x in kx) + f" -> {f(k0)}" + ('' if c0 is None or not k0 else f" | c0 / |K0| {c0 / abs(k0):+.5f}"))
pr("=== H944v: K wodoru d1, d2 jednego znaku, |d2| / |d1| w [0,1; 0,4] ===")
okv = {}
for ch in HCH:
    ok = True
    for n in (1, 2):
        kx = R[(ch, n)]['kx']
        if None in kx: pr(f"  {ch} {n}S: brak"); ok = False; continue
        d1, d2 = kx[1] - kx[0], kx[2] - kx[1]; q = abs(d2) / abs(d1) if d1 else float('inf'); o = d1 * d2 > 0 and 0.1 <= q <= 0.4; ok &= o
        pr(f"  {ch} {n}S: d1 {d1:+.5f} d2 {d2:+.5f} |d2|/|d1| {q:.3f} -> {'T' if o else 'N'}")
    okv[ch] = ok
pr(f"H944v: " + ', '.join(f"{c} {'T' if okv[c] else 'N'}" for c in HCH) + f" -> {'TAK' if all(okv.values()) else 'NIE'}")
pr("=== H944c (GLOWNA C): c_wodor(0) / |K_wodor(0)| w [0,7; 1,3] x e_Ps(n) ===")
EPS = {}
for n in (1, 2):
    v = [R[(p, n)]['c0'] / abs(R[(p, n)]['k0']) for p in PCH if R[(p, n)]['c0'] is not None and R[(p, n)]['k0']]
    EPS[n] = np.mean(v) if len(v) == 2 else None; pr(f"  e_Ps {n}S: {f(EPS[n])} (p-Ps / o-Ps " + ' / '.join(f(x) for x in v) + ")")
okc = {}; C0 = {}
for ch in HCH:
    ok = True
    for n in (1, 2):
        q = R[(ch, n)]
        if q['c0'] is None or not q['k0'] or EPS[n] is None: pr(f"  {ch} {n}S: brak"); ok = False; continue
        rr = q['c0'] / abs(q['k0']) / EPS[n]; o = 0.7 <= rr <= 1.3; ok &= o; C0[(ch, n)] = q['c0'] - EPS[n] * abs(q['k0'])
        pr(f"  {ch} {n}S: c(0) {q['c0']:+.5f} |K(0)| {abs(q['k0']):.5f} c / |K| {q['c0'] / abs(q['k0']):+.5f} / e_Ps = {rr:+.3f} -> {'T' if o else 'N'} | c0 = c(0) - e_Ps |K(0)| {C0[(ch, n)]:+.5f} ueV")
    okc[ch] = ok
pr(f"H944c (GLOWNA C): " + ', '.join(f"{c} {'T' if okc[c] else 'N'}" for c in HCH) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
pr("=== RAPORT: przesuniecie poziomu wodoru c(0) - c(H) i linia (2S - 1S) ===")
for ch in HCH:
    d = {n: (None if R[(ch, n)]['c0'] is None or R[(ch, n)]['cx'][0] is None else R[(ch, n)]['c0'] - R[(ch, n)]['cx'][0]) for n in (1, 2)}
    if None in d.values(): pr(f"  {ch}: brak"); continue
    pr(f"  {ch}: 1S {d[1]:+.5f} 2S {d[2]:+.5f} ueV | linia {E2MZ(d[2] - d[1]):+.3f} MHz ({d[2] - d[1]:+.5f} ueV)")
pr("=== RAPORT linie: bez nowych liczb poza powyzszym (q 10 tylko; o-Ps +3,48e-7 od Fee 1993 (940); wodor Z -2,36e-9 od Parthey 2011, F=0 / F=1 -2,55e-8 / -2,57e-8) ===")
