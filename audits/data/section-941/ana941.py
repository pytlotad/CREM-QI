# Audit 941: rules H941r, e, d + report (pre-registered in prereg941.txt).  No runs; archives as ana940 (+ hydrogen at H from 923).
# E = s^2 R00 - F_cl; a = s^2 R_ref(n, 1/2) - F_cl; b = s^2 [R_ref(J, L) - R_ref(n, 1/2)] (same limits); c = E - a - b.  Limits as 940 (M2, then k, then q).
import os, math, tarfile, numpy as np
D941 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D941, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D941; __file__ = os.path.join(D, 'ana941.py')
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; E2MZ = lambda x: x / (HA_EV * 1e6) * HA_MHZ
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6
U = {'pPs': 'U0', 'oPs': 'U1'}; FEE = 1233607216.4; PCH = ('pPs', 'oPs'); HCH = ('Z', 'F0', 'F1'); STEPS = ('H', 'H2', 'H4')
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
def nmof(ch, n, q, kt):
    if ch in PCH: return f"P_P_P_{ch}_n{n}_L1_q{q}_{kt}"
    return f"P_Q_H_Z_n{n}_L1_q{q}_{kt}" if ch == 'Z' else f"P_F_H_{ch}_n{n}_L1_q{q}_{kt}"
A = {}
for sec, parts in (('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz')), ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz')), ('930', ('runs930.tar.xz',)), ('939', ('runs939.tar.xz',))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if not (b.endswith('.txt') and '_L1_q' in b): continue
                if sec == '923' and b.startswith('P_'): A[('H', b[:-4])] = tf.extractfile(m).read(); continue
                if 'P_P_P_' not in b or b.startswith('P_P_P_'): continue
                pre, nm = b.split('_P_P_P_')[0], 'P_P_P_' + b.split('_P_P_P_')[1][:-4]
                if sec == '929' and pre in ('H2', 'H4'): A[(pre, nm)] = tf.extractfile(m).read()
                if sec == '930' and pre in ('P4', 'S4'): A[('H4', nm)] = tf.extractfile(m).read()
                if sec == '930' and pre == 'S2': A[('H2', nm)] = tf.extractfile(m).read()
RS = {}
for st in STEPS:
    for ch in PCH + HCH:
        if ch in HCH and st != 'H': continue
        for n in (1, 2):
            for q in QS:
                for kt, v in KT[n]:
                    k = (st, nmof(ch, n, q, kt))
                    if k not in A: continue
                    r = meas(k[1], A[k].decode().splitlines(), n, 0.5, v)
                    if 'Ek' in r: r['pos'] = Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rref(r['mu'], r['M'], r['C'], n, 0.5)
                    RS[(st, ch, n, q, kt)] = r
pr(f"=== dane: Ps {sum(1 for k in RS if k[1] in PCH)} biegow (oczekiwane 108), wodor przy H {sum(1 for k in RS if k[1] in HCH)} (oczekiwane 54) ===")
bad = [k for k, r in RS.items() if 'Ek' not in r or r['st'] or not held(r)]; pr(f"  bez trzymania / STOP: {bad if bad else 0}")
def m2(xs): M = np.vstack([np.ones(3), np.array([1, .5, .25]) ** 2, np.array([1, .5, .25]) ** 3]).T; return np.linalg.solve(M, np.array(xs))[0]
def lim2(ch, n, key, how):
    R0 = []
    for q in QS:
        xs = [m2([RS[(st, ch, n, q, kt)][key] for st in STEPS]) if how == 'M2' else RS[(how, ch, n, q, kt)][key] for kt, _ in KT[n]]
        R0.append(np.polyfit([v for _, v in KT[n]], xs, 1)[1])
    return np.polyfit(QS, R0, 1)[1]
def parts(ch, n, how):
    sp = 'P' if ch in PCH else 'H'; r = RS[('H', ch, n, 10, KT[n][1][0])]; Fc = MZ2E(EB[sp][f'F_n{n}_L1'])
    E = UE(lim2(ch, n, 'D', how)) - Fc; a = UE(Rref(r['mu'], r['M'], r['C'], n, 0.5)) - Fc; b = UE(lim2(ch, n, 'pos', how))
    return dict(E=E, a=a, b=b, c=E - a - b, Fc=Fc, Rr=UE(Rref(r['mu'], r['M'], r['C'], n, 0.5)))
P = {(ch, n): parts(ch, n, 'M2') for ch in PCH for n in (1, 2)}
pr("=== H941r: odtworzenie 940 (E M2, linia o-Ps) ===")
REF = {('pPs', 1): 7.9398, ('pPs', 2): 9.8564, ('oPs', 1): 8.1418, ('oPs', 2): 9.8695}
def nu_sil(ch): a = EA['P']; return 0.75 * a['binding_MHz'] + (a['F_n2_L1'] + a[f'{U[ch]}_n2_L1']) - (a['F_n1_L1'] + a[f'{U[ch]}_n1_L1'])
NU = {ch: nu_sil(ch) + E2MZ(P[(ch, 2)]['E'] - P[(ch, 1)]['E']) for ch in PCH}
okr = all(abs(P[k]['E'] - REF[k]) <= 5e-4 for k in REF) and abs(NU['oPs'] - 1233607645.844) <= 1e-3
for k in REF: pr(f"  {k[0]} {k[1]}S: E {P[k]['E']:+.4f} (940 {REF[k]:+.4f})")
pr(f"  linia o-Ps {NU['oPs']:,.3f} MHz (940 1,233,607,645.844); p-Ps {NU['pPs']:,.3f} MHz"); pr(f"H941r: {'TAK' if okr else 'NIE'}")
pr("=== H941e: linia silnika z p912 (o-Ps 1 233 607 228,081 MHz do 0,01 MHz) ===")
oke = abs(nu_sil('oPs') - 1233607228.081) <= 0.01
for ch in PCH: pr(f"  {ch}: {nu_sil(ch):,.3f} MHz = {2.99792458e11 / nu_sil(ch):.6f} nm = {nu_sil(ch) / HA_MHZ * HA_EV:.8f} eV" + (f" | Fee 1993 {nu_sil(ch) - FEE:+.3f} MHz = {(nu_sil(ch) - FEE) / FEE:+.3e} = {MZ2E(nu_sil(ch) - FEE):+.4f} ueV" if ch == 'oPs' else ''))
pr(f"H941e: {'TAK' if oke else 'NIE'}")
pr("=== czesci poziomow [ueV]: E = a (cel R_ref - F_cl) + b (polozenie J, L) + c (dynamika przy wlasnym J, L); R_ref(n, 1/2) i F_cl ===")
for ch in PCH:
    for n in (1, 2):
        p = P[(ch, n)]; pr(f"  {ch} {n}S: E {p['E']:+.4f} = a {p['a']:+.4f} + b {p['b']:+.4f} + c {p['c']:+.4f} | s^2 R_ref {p['Rr']:+.4f} F_cl {p['Fc']:+.4f}")
pr("=== H941d (GLOWNA D): linia od Fee = reszta silnika + da + db + dc [MHz / ueV]; jedna czesc |dx| >= 0,7 |dE| ze znakiem dE ===")
okd = {}; hit = {}
for ch in PCH:
    d = {k: P[(ch, 2)][k] - P[(ch, 1)][k] for k in ('E', 'a', 'b', 'c')}; hit[ch] = [k for k in 'abc' if abs(d[k]) >= 0.7 * abs(d['E']) and d[k] * d['E'] > 0]
    res = (nu_sil(ch) - FEE) if ch == 'oPs' else None
    pr(f"  {ch}: dE {E2MZ(d['E']):+.3f} MHz ({d['E']:+.4f} ueV) = da {E2MZ(d['a']):+.3f} ({d['a']:+.4f}) + db {E2MZ(d['b']):+.3f} ({d['b']:+.4f}) + dc {E2MZ(d['c']):+.3f} ({d['c']:+.4f})"
       + (f" | reszta silnika {res:+.3f} MHz; razem od Fee {res + E2MZ(d['E']):+.3f} MHz" if res is not None else '') + f" | czesci >= 0,7: {hit[ch] if hit[ch] else 'brak'}")
okd = all(len(hit[c]) == 1 for c in PCH) and hit['pPs'] == hit['oPs']
pr(f"H941d (GLOWNA D): {'TAK (' + hit['oPs'][0] + ')' if okd else 'NIE'}")
pr("=== o-Ps - p-Ps na czesc [ueV] ===")
for n in (1, 2): pr(f"  {n}S: " + ' | '.join(f"{k} {P[('oPs', n)][k] - P[('pPs', n)][k]:+.4f}" for k in ('E', 'a', 'b', 'c')))
pr("=== RAPORT wodor przy H (granice k, q; bez granicy h) [ueV] ===")
for ch in HCH:
    for n in (1, 2):
        try: p = parts(ch, n, 'H'); pr(f"  {ch:2s} {n}S: E {p['E']:+.4f} = a {p['a']:+.4f} + b {p['b']:+.4f} + c {p['c']:+.4f}")
        except KeyError as e: pr(f"  {ch:2s} {n}S: brak ({e})")
pr("=== RAPORT Ps przy H (te same granice, bez granicy h) -- dla porownania z wodorem [ueV] ===")
for ch in PCH:
    for n in (1, 2): p = parts(ch, n, 'H'); pr(f"  {ch} {n}S: E {p['E']:+.4f} = a {p['a']:+.4f} + b {p['b']:+.4f} + c {p['c']:+.4f}")
