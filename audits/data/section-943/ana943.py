# Audit 943: rules H943b, h, s, w + report (pre-registered in prereg943.txt).  Written after the start of the runs, before the results.
# q 10.  Parts as 942: E = s^2 R0 - F_cl, a = s^2 R_ref(n, 1/2) - F_cl, b = s^2 P0, c = E - a - b; dc = c(CANON 0) - c(base) at the same step.
# Base H: archive 923; base H2: Ps 1S archive 929 (H2_), 2S archive 930 (S2_); Ps CANON 0 at H: archive 942 (NC_); new: P2_ (Ps H2), HN_ (hydrogen H), K_.
import os, math, tarfile, numpy as np
D943 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D943, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D943; __file__ = os.path.join(D, 'ana943.py')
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
AR = {}
def grab(sec, parts, pref, key):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if b.endswith('.txt') and '_q10_' in b and b.startswith(pref): AR[(key, b[len(pref) - len('P_') if pref.endswith('P_') and False else len(pref):-4])] = tf.extractfile(m).read()
grab('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), '', 'B_H')
grab('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz'), 'H2_', 'B_H2')
grab('930', ('runs930.tar.xz',), 'S2_', 'B_H2')
grab('942', ('runs942.tar.xz',), 'NC_', 'N_H')
def raw(arm, nm):
    if (arm, nm) in AR: return AR[(arm, nm)]
    pf = {'N_H2': 'P2_', 'N_HH': 'HN_', 'K': 'K_'}.get(arm)
    if pf is None: return None
    p = os.path.join(O, f"{pf}{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
# arm keys: B_H (base, step H), B_H2 (base Ps, H2), N_H (Ps CANON 0 at H, 942), N_H2 (Ps CANON 0 at H2, new), N_HH (hydrogen CANON 0 at H, new)
pr("=== H943b: K (wodor Z 1S q 10 k 1 przy H) = archiwum 923 bajtowo ===")
kn = nmof('Z', 1, 'k10'); kb = raw('K', kn); okb = kb is not None and kb == AR.get(('B_H', kn))
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H943b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
SETS = [('B_H', ch) for ch in PCH + HCH] + [('B_H2', ch) for ch in PCH] + [('N_H', ch) for ch in PCH] + [('N_H2', ch) for ch in PCH] + [('N_HH', ch) for ch in HCH]
RS = {}
for a, ch in SETS:
    for n in (1, 2):
        for kt, v in KT[n]:
            b = raw(a, nmof(ch, n, kt))
            if b is None: RS[(a, ch, n, kt)] = None; continue
            r = meas('x', b.decode().splitlines(), n, 0.5, v)
            if 'Ek' in r: r['pos'] = Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rref(r['mu'], r['M'], r['C'], n, 0.5); r['held'] = held(r)
            RS[(a, ch, n, kt)] = r
pr("=== per bieg: s^2 D - F_cl, s^2 pos, J_tot - n, L - 1/2, trzymanie ===")
for (a, ch, n, kt), r in RS.items():
    sp = 'P' if ch in PCH else 'H'
    if r is None: pr(f"  {a:4s} {ch:3s} {n}S {kt}: brak"); continue
    if 'Ek' not in r: pr(f"  {a:4s} {ch:3s} {n}S {kt}: za malo cykli {r['st'] or ''}"); continue
    pr(f"  {a:4s} {ch:3s} {n}S {kt}: D {UE(r['D']) - MZ2E(EB[sp][f'F_n{n}_L1']):+.4f} pos {UE(r['pos']):+.4f} | J_tot - n {r['Jt'] - n:+.3e} L - 1/2 {r['Lk'] - 0.5:+.3e} | cykle {r['ncyc']} | trzymanie {'T' if r['held'] else 'N'}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H943h: 0 STOP i trzymanie w 30 nowych biegach (N_H2, N_HH) ===")
xs = [k for k in RS if k[0] in ('N_H2', 'N_HH')]; bad = [k for k in xs if RS[k] is None or 'Ek' not in RS[k] or RS[k]['st'] or not RS[k]['held']]
okh = len(xs) == 30 and not bad; pr(f"  biegi {len(xs)}, zle {bad if bad else 0}"); pr(f"H943h: {'TAK' if okh else 'NIE'}")
def parts(a, ch, n):
    rs = [RS.get((a, ch, n, kt)) for kt, _ in KT[n]]
    if any(r is None or 'Ek' not in r for r in rs): return None
    sp = 'P' if ch in PCH else 'H'; k = [v for _, v in KT[n]]; R0 = np.polyfit(k, [r['D'] for r in rs], 1)[1]; P0 = np.polyfit(k, [r['pos'] for r in rs], 1)[1]; r = rs[0]
    Fc = MZ2E(EB[sp][f'F_n{n}_L1']); E = UE(R0) - Fc; aa = UE(Rref(r['mu'], r['M'], r['C'], n, 0.5)) - Fc; b = UE(P0)
    return dict(E=E, a=aa, b=b, c=E - aa - b, held=all(x['held'] for x in rs), mM=r['M'] and None)
PT = {(a, ch, n): parts(a, ch, n) for a, ch in SETS for n in (1, 2)}
pr("=== czesci [ueV] (q 10): E = a + b + c ===")
for a, ch in SETS:
    pr(f"  {a:4s} {ch:3s}: " + ' | '.join(f"{n}S brak" if PT[(a, ch, n)] is None else f"{n}S E {PT[(a, ch, n)]['E']:+.4f} a {PT[(a, ch, n)]['a']:+.4f} b {PT[(a, ch, n)]['b']:+.4f} c {PT[(a, ch, n)]['c']:+.4f}" + ('' if PT[(a, ch, n)]['held'] else ' (bez trzymania)') for n in (1, 2)))
def dc(na, ba, ch, n):
    p, q = PT.get((na, ch, n)), PT.get((ba, ch, n)); return None if p is None or q is None else p['c'] - q['c']
f = lambda x, fm='+.4f': 'brak' if x is None else format(x, fm)
pr("=== dc = c(CANON 0) - c(baza) [ueV]; udzial kanoniczny K = -dc ===")
DC = {}
for ch in PCH:
    for n in (1, 2): DC[(ch, n, 'H')] = dc('N_H', 'B_H', ch, n); DC[(ch, n, 'H2')] = dc('N_H2', 'B_H2', ch, n)
for ch in HCH:
    for n in (1, 2): DC[(ch, n, 'H')] = dc('N_HH', 'B_H', ch, n)
for (ch, n, st), v in DC.items(): pr(f"  {ch:3s} {n}S {st:2s}: dc {f(v)}" + (f" | c baza {PT[('B_' + st, ch, n)]['c']:+.4f} | c / K {PT[('B_' + st, ch, n)]['c'] / -v:+.5f}" if v else ''))
pr("=== H943s: Ps |dc(H2) - dc(H)| <= 0,01 |dc(H)| w 1S i 2S, oba kanaly ===")
oks = {}
for ch in PCH:
    ok = True
    for n in (1, 2):
        a_, b_ = DC[(ch, n, 'H')], DC[(ch, n, 'H2')]; o = a_ is not None and b_ is not None and abs(b_ - a_) <= 0.01 * abs(a_); ok &= o
        pr(f"  {ch} {n}S: dc H {f(a_)} H2 {f(b_)} roznica {f(None if a_ is None or b_ is None else b_ - a_)} ({f(None if a_ is None or b_ is None else (b_ - a_) / a_, '+.4%')}) -> {'T' if o else 'N'}")
    oks[ch] = ok
pr(f"H943s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== H943w (GLOWNA W): wodor dc(wodor) / dc(Ps) w [1/3; 3] x c(wodor) / c(Ps), kazdy stan i n (przy H, q 10) ===")
okw = {}
for ch in HCH:
    ok = True
    for n in (1, 2):
        dps = np.mean([DC[(p, n, 'H')] for p in PCH]); cps = np.mean([PT[('B_H', p, n)]['c'] for p in PCH]); dh = DC[(ch, n, 'H')]; ch_ = PT[('B_H', ch, n)]
        if dh is None or ch_ is None: pr(f"  {ch} {n}S: brak"); ok = False; continue
        rd, rc = dh / dps, ch_['c'] / cps; q = rd / rc; o = 1 / 3 <= q <= 3 and PT[('N_HH', ch, n)]['held']; ok &= o
        pr(f"  {ch} {n}S: dc wodor {dh:+.5f} / Ps {dps:+.3f} = {rd:+.3e} | c wodor {ch_['c']:+.5f} / Ps {cps:+.4f} = {rc:+.3e} | stosunek {q:+.3f} -> {'T' if o else 'N'}")
    okw[ch] = ok
pr(f"H943w (GLOWNA W): " + ', '.join(f"{c} {'T' if okw[c] else 'N'}" for c in HCH) + f" -> {'TAK' if all(okw.values()) else 'NIE'}")
pr("=== RAPORT: K(1S) / K(2S); K wodoru w jednostkach (m / M) K(Ps) ===")
r0 = RS[('B_H', 'Z', 1, 'k10')]; mM = None
for ch in PCH + HCH:
    a1, a2 = DC[(ch, 1, 'H')], DC[(ch, 2, 'H')]
    if a1 and a2: pr(f"  {ch:3s}: K 1S {-a1:+.5f} 2S {-a2:+.5f} ueV, K1S / K2S {a1 / a2:+.3f}")
MR = 1836.15267343
for ch in HCH:
    for n in (1, 2):
        dh = DC[(ch, n, 'H')]
        if dh is not None: pr(f"  {ch} {n}S: K wodor / K Ps x (M / m) {dh / np.mean([DC[(p, n, 'H')] for p in PCH]) * MR:+.4f}")
pr("=== RAPORT linie: bez nowych liczb (o-Ps +3,48e-7 od Fee 1993 (940); wodor Z -2,36e-9 od Parthey 2011, F=0 / F=1 -2,55e-8 / -2,57e-8) ===")
