# Audit 942: rules H942b, h, m, f + report (pre-registered in prereg942.txt).  Written after the start of the runs, before the results.
# q 10, step H.  Per arm / state / channel: R0, P0 = linear k -> 0 of D, pos; E = s^2 R0 - F_cl, a = s^2 R_ref(n, 1/2) - F_cl, b = s^2 P0, c = E - a - b.
import os, math, tarfile, numpy as np
D942 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D942, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D942; __file__ = os.path.join(D, 'ana942.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; E2MZ = lambda x: x / (HA_EV * 1e6) * HA_MHZ
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = eng('H', 'A'), eng('P', 'B'); s2 = (137.0 / EA['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6
PCH = ('pPs', 'oPs'); ARMS = ('B', 'ND', 'NX', 'NL', 'NC'); KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
nmof = lambda ch, n, kt: f"P_P_P_{ch}_n{n}_L1_q10_{kt}"
A923 = {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('P_P_P_') and '_q10_' in b and b.endswith('.txt'): A923[b[:-4]] = tf.extractfile(m).read()
def raw(arm, nm):
    if arm == 'B': return A923.get(nm)
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
pr("=== H942b: K (P_P_P_pPs_n1 q 10 k 1 przy H) = archiwum 923 bajtowo ===")
kn = nmof('pPs', 1, 'k10'); kb = raw('K', kn); okb = kb is not None and kb == A923.get(kn)
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H942b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
RS = {}
for a in ARMS:
    for ch in PCH:
        for n in (1, 2):
            for kt, v in KT[n]:
                b = raw(a, nmof(ch, n, kt))
                if b is None: RS[(a, ch, n, kt)] = None; continue
                r = meas('x', b.decode().splitlines(), n, 0.5, v)
                if 'Ek' in r: r['pos'] = Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rref(r['mu'], r['M'], r['C'], n, 0.5); r['held'] = held(r)
                RS[(a, ch, n, kt)] = r
pr("=== per bieg: s^2 D - F_cl, s^2 pos, J_tot - n, L - 1/2, trzymanie ===")
for (a, ch, n, kt), r in RS.items():
    if r is None: pr(f"  {a:2s} {ch} {n}S {kt}: brak"); continue
    if 'Ek' not in r: pr(f"  {a:2s} {ch} {n}S {kt}: za malo cykli {r['st'] or ''}"); continue
    pr(f"  {a:2s} {ch} {n}S {kt}: D {UE(r['D']) - MZ2E(EB[f'F_n{n}_L1']):+.4f} pos {UE(r['pos']):+.4f} | J_tot - n {r['Jt'] - n:+.3e} L - 1/2 {r['Lk'] - 0.5:+.3e} dryf J {r['dr']:+.1e} dryf L {r['dL']:+.1e} | cykle {r['ncyc']} | trzymanie {'T' if r['held'] else 'N'}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H942h: 0 STOP w 48 biegach; ND trzyma 12 / 12; trzymanie na ramie ===")
xs = [k for k in RS if k[0] != 'B']; stop = [k for k in xs if RS[k] is None or 'Ek' not in RS[k] or RS[k]['st']]
HELD = {a: all(RS[k] is not None and 'Ek' in RS[k] and RS[k]['held'] for k in RS if k[0] == a) for a in ARMS}
for a in ARMS: pr(f"  {a}: trzymanie {sum(1 for k in RS if k[0] == a and RS[k] is not None and 'Ek' in RS[k] and RS[k]['held'])} / 12")
okh = len(xs) == 48 and not stop and HELD['ND']; pr(f"  STOP / brak: {stop if stop else 0}"); pr(f"H942h: {'TAK' if okh else 'NIE'}")
pr("=== H942m: ND kolumny ruchu (t, J_tot, L, dtheta-2pi) bajtowo jak B ===")
nm_ok = 0
for ch in PCH:
    for n in (1, 2):
        for kt, _ in KT[n]:
            x, y = raw('ND', nmof(ch, n, kt)), raw('B', nmof(ch, n, kt)); ok = False
            if x is not None and y is not None:
                cx, cy = _load(x.decode().splitlines())[1], _load(y.decode().splitlines())[1]
                ok = all(len(cx[k]) == len(cy[k]) and np.array_equal(cx[k], cy[k]) for k in ('t', 'J_tot', 'L', 'dtheta-2pi'))
            nm_ok += ok
pr(f"  {nm_ok} / 12"); pr(f"H942m: {'TAK' if nm_ok == 12 else 'NIE'}")
def parts(a, ch, n):
    rs = [RS[(a, ch, n, kt)] for kt, _ in KT[n]]
    if any(r is None or 'Ek' not in r for r in rs): return None
    k = [v for _, v in KT[n]]; R0 = np.polyfit(k, [r['D'] for r in rs], 1)[1]; P0 = np.polyfit(k, [r['pos'] for r in rs], 1)[1]; r = rs[0]
    Fc = MZ2E(EB[f'F_n{n}_L1']); E = UE(R0) - Fc; aa = UE(Rref(r['mu'], r['M'], r['C'], n, 0.5)) - Fc; b = UE(P0)
    return dict(E=E, a=aa, b=b, c=E - aa - b, held=all(x['held'] for x in rs))
PT = {(a, ch, n): parts(a, ch, n) for a in ARMS for ch in PCH for n in (1, 2)}
pr("=== czesci [ueV] (q 10, H): E = a + b + c; dc = c(X) - c(B); linia: dc2S - dc1S [MHz] ===")
for ch in PCH:
    for a in ARMS:
        s = f"  {ch} {a:2s}:"
        for n in (1, 2):
            p = PT[(a, ch, n)]
            if p is None: s += f" | {n}S brak"; continue
            s += f" | {n}S E {p['E']:+.4f} a {p['a']:+.4f} b {p['b']:+.4f} c {p['c']:+.4f}" + ('' if a == 'B' else f" dc {p['c'] - PT[('B', ch, n)]['c']:+.4f}") + ('' if p['held'] else ' (bez trzymania)')
        if a != 'B' and PT[(a, ch, 1)] and PT[(a, ch, 2)]:
            d = (PT[(a, ch, 2)]['c'] - PT[('B', ch, 2)]['c']) - (PT[(a, ch, 1)]['c'] - PT[('B', ch, 1)]['c']); s += f" | linia dc {E2MZ(d):+.2f} MHz ({d:+.4f} ueV)"
        pr(s)
pr("=== H942f (GLOWNA F): dokladnie jedno ramie (z trzymaniem) |c(X)| <= 0,3 |c(B)| w 1S i 2S, oba kanaly ===")
hit = []
for a in ARMS[1:]:
    ok = all(PT[(a, ch, n)] is not None and PT[(a, ch, n)]['held'] and abs(PT[(a, ch, n)]['c']) <= 0.3 * abs(PT[('B', ch, n)]['c']) for ch in PCH for n in (1, 2))
    pr(f"  {a}: " + ', '.join(f"{ch} {n}S c/c_B {PT[(a, ch, n)]['c'] / PT[('B', ch, n)]['c']:+.3f}" if PT[(a, ch, n)] else f"{ch} {n}S brak" for ch in PCH for n in (1, 2)) + f" -> {'T' if ok else 'N'}")
    if ok: hit.append(a)
pr(f"H942f (GLOWNA F): {'TAK (' + hit[0] + ')' if len(hit) == 1 else 'NIE'}" + (f" (trafienia {hit})" if len(hit) > 1 else ''))
pr("=== RAPORT ND: czlon Darwina w mierze (Eev z EFIX 0 ma +T_D zamiast -T_D): c(ND) - c(B) = 2 <T_D w zdarzeniu> ===")
for ch in PCH:
    for n in (1, 2):
        p, q = PT[('ND', ch, n)], PT[('B', ch, n)]
        if p: pr(f"  {ch} {n}S: c(ND) - c(B) {p['c'] - q['c']:+.4f} ueV, czlon Darwina (znak Jacksona) w poziomie {-(p['c'] - q['c']) / 2:+.4f} ueV")
