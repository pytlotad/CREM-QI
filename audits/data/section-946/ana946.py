# Audit 946: rules H946b, h, j, d + report (pre-registered in prereg946.txt).  Written after the start of the runs, before the results.
# Base: archive 923 (step H, DARW 0); new: out/runs D_ (DARW 1), K_.  Per series (q): E0, J0 = linear k -> 0 of Ek (Eev) and J_tot; E00, J00 = linear q -> 0.
# dE = E00(D) - E00(base), dJ = J00(D) - J00(base); targets dE_c = mu / (2 C^2 n^3), dJ_c = 1 / (2 C^2).  GHz via s^2.
import os, math, tarfile, numpy as np
D946 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D946, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D946; __file__ = os.path.join(D, 'ana946.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
GHZ = lambda x: s2 * x * HA_MHZ / 1e3; UEV = lambda x: s2 * x * HA_EV * 1e6; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}; SP = {'Z': 'H', 'F0': 'H', 'F1': 'H', 'pPs': 'P', 'oPs': 'P'}
HCH, PCH = ('Z', 'F0', 'F1'), ('pPs', 'oPs'); U = {'Z': None, 'F0': 'U0', 'F1': 'U1', 'pPs': 'U0', 'oPs': 'U1'}
CEN = 2466061413.187035; MEAS = {'Z': CEN, 'F1': CEN - 310.712, 'F0': CEN + 932.137}
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
nmof = lambda ch, n, q, kt: f"{PRE[ch]}_n{n}_L1_q{q}_{kt}"
A923 = {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith('P_') and b.endswith('.txt'): A923[b[:-4]] = tf.extractfile(m).read()
def raw(arm, nm):
    if arm == 'B': return A923.get(nm)
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
pr("=== H946b: K (Z 1S q 10 k 1, DARW 0) = archiwum 923 bajtowo ===")
kn = nmof('Z', 1, 10, 'k10'); kb = raw('K', kn); okb = kb is not None and kb == A923.get(kn)
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H946b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def ser(arm, ch, n, q):
    rs = []
    for kt, v in KT[n]:
        b = raw(arm, nmof(ch, n, q, kt))
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), n, 0.5, v))
    if any('Ek' not in r for r in rs): return dict(bad=True, rs=rs)
    k = [r['k'] for r in rs]; f0 = lambda key: np.polyfit(k, [r[key] for r in rs], 1)[1]
    return dict(bad=False, rs=rs, E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), R0=f0('D'), P0=f0('dph'), Rr=np.mean([r['Rr'] for r in rs]), dS=dphiS(rs[0]['C'], 0.5),
                held=all(held(r) for r in rs), st=[r['st'] for r in rs if r['st']], mu=rs[0]['mu'], C=rs[0]['C'])
S = {(arm, ch, n, q): ser(arm, ch, n, q) for arm in ('B', 'D') for ch in HCH + PCH for n in (1, 2) for q in QS}
pr("=== per seria (k -> 0): E0, J0 - n, L0 - 1/2; trzymanie ===")
for (arm, ch, n, q), g in S.items():
    if g is None: continue
    if g['bad']: pr(f"  {arm} {ch:3s} {n}S q {q:3d}: za malo cykli / STOP {[r['st'] for r in g['rs']]}"); continue
    pr(f"  {arm} {ch:3s} {n}S q {q:3d}: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - n:+.4e} | L0 - 1/2 {g['L0'] - 0.5:+.3e} | trzymanie {'T' if g['held'] else 'N'}" + (f" | {g['st']}" if g['st'] else ''))
pr("=== H946h: 0 STOP i trzymanie w 54 biegach wodoru (DARW 1) ===")
bad = [(ch, n, q) for ch in HCH for n in (1, 2) for q in QS if S[('D', ch, n, q)] is None or S[('D', ch, n, q)]['bad'] or S[('D', ch, n, q)]['st'] or not S[('D', ch, n, q)]['held']]
okh = not bad; pr(f"  zle serie: {bad if bad else 0}"); pr(f"H946h: {'TAK' if okh else 'NIE'}")
def lq(arm, ch, n, key):
    v = [S[(arm, ch, n, q)] for q in QS]
    if any(g is None or g['bad'] for g in v): return None
    return np.polyfit(QS, [g[key] for g in v], 1)[1]
R = {}
pr("=== dE, dJ: per q (k -> 0) i granica q -> 0; cele dE_c = mu / (2 C^2 n^3), dJ_c = 1 / (2 C^2) ===")
for ch in HCH:
    for n in (1, 2):
        g = S[('B', ch, n, 10)]; mu, C = g['mu'], g['C']; dEc, dJc = mu / (2 * C * C * n ** 3), 1 / (2 * C * C)
        per = []
        for q in QS:
            a, b = S[('D', ch, n, q)], S[('B', ch, n, q)]
            per.append(None if a is None or b is None or a['bad'] or b['bad'] else (a['E0'] - b['E0'], a['J0'] - b['J0']))
        E = [lq(arm, ch, n, 'E0') for arm in ('D', 'B')]; J = [lq(arm, ch, n, 'J0') for arm in ('D', 'B')]
        dE = None if None in E else E[0] - E[1]; dJ = None if None in J else J[0] - J[1]
        R[(ch, n)] = dict(dE=dE, dJ=dJ, dEc=dEc, dJc=dJc)
        pr(f"  {ch:3s} {n}S: per q dE/dE_c " + ' / '.join('brak' if p is None else f"{p[0] / dEc:.5f}" for p in per) + " | dJ/dJ_c " + ' / '.join('brak' if p is None else f"{p[1] / dJc:.5f}" for p in per)
           + (' | granica: brak' if dE is None or dJ is None else f" | granica dE {GHZ(dE):.4f} GHz ({UEV(dE):+.3f} ueV) dE/dE_c {dE / dEc:.5f} (cel {GHZ(dEc):.4f} GHz) | dJ {dJ:+.5e} dJ/dJ_c {dJ / dJc:.5f}"))
pr("=== H946j: dJ / dJ_c w [0,95; 1,05], 1S i 2S ===")
okj = {ch: all(R[(ch, n)]['dJ'] is not None and 0.95 <= R[(ch, n)]['dJ'] / R[(ch, n)]['dJc'] <= 1.05 for n in (1, 2)) for ch in HCH}
pr(f"H946j: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okj.items()) + f" -> {'TAK' if all(okj.values()) else 'NIE'}")
pr("=== H946d (GLOWNA D): dE / dE_c w [0,99; 1,01] w 1S i 2S; dE(2S) / dE(1S) w [0,99; 1,01] x 1/8 ===")
okd = {}
for ch in HCH:
    a, b = R[(ch, 1)], R[(ch, 2)]
    if a['dE'] is None or b['dE'] is None: okd[ch] = False; pr(f"  {ch}: brak"); continue
    r = b['dE'] / a['dE'] * 8; o1, o2, o3 = 0.99 <= a['dE'] / a['dEc'] <= 1.01, 0.99 <= b['dE'] / b['dEc'] <= 1.01, 0.99 <= r <= 1.01; okd[ch] = o1 and o2 and o3
    pr(f"  {ch}: 1S {a['dE'] / a['dEc']:.5f} {'T' if o1 else 'N'} | 2S {b['dE'] / b['dEc']:.5f} {'T' if o2 else 'N'} | 8 x 2S / 1S {r:.5f} {'T' if o3 else 'N'}")
pr(f"H946d (GLOWNA D): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okd.items()) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== RAPORT: zmiana L, precesji i czesci wzglednej (R00 / R_ref) wobec bazy 923 (granice k, q) ===")
for ch in HCH:
    for n in (1, 2):
        x = {arm: dict(L=lq(arm, ch, n, 'L0'), P=lq(arm, ch, n, 'P0'), R=lq(arm, ch, n, 'R0')) for arm in ('B', 'D')}; g = S[('B', ch, n, 10)]
        if None in (x['B']['L'], x['D']['L']): pr(f"  {ch} {n}S: brak"); continue
        pr(f"  {ch:3s} {n}S: L00 - 1/2 baza {x['B']['L'] - 0.5:+.3e} DARW {x['D']['L'] - 0.5:+.3e} | P00/dphi_S baza {x['B']['P'] / g['dS']:.5f} DARW {x['D']['P'] / g['dS']:.5f} | R00/R_ref baza {x['B']['R'] / g['Rr']:.5f} DARW {x['D']['R'] / g['Rr']:.5f}")
pr("=== RAPORT Ps (q 10, k -> 0): dE wobec alfa^2 / (4 n^3) (import 17 Ps) ===")
for ch in PCH:
    for n in (1, 2):
        a, b = S[('D', ch, n, 10)], S[('B', ch, n, 10)]
        if a is None or b is None or a['bad'] or b['bad']: pr(f"  {ch} {n}S: brak / STOP"); continue
        dEc = b['mu'] / (2 * b['C'] ** 2 * n ** 3); d = a['E0'] - b['E0']
        pr(f"  {ch} {n}S: dE {GHZ(d):.4f} GHz ({UEV(d):+.3f} ueV) dE/dE_c {d / dEc:.5f} (cel {GHZ(dEc):.4f} GHz) | dJ/dJ_c {(a['J0'] - b['J0']) * 2 * b['C'] ** 2:.5f} | trzymanie {'T' if a['held'] else 'N'}")
pr("=== RAPORT linia 1S-2S przy H z Darwinem z dynamiki zamiast importu: nu(923) - (F_eng - F_cl)(2S - 1S) + s^2 (dE(2S) - dE(1S)) ===")
B = EA['H']['binding_MHz']
for ch in HCH:
    R00 = {n: lq('B', ch, n, 'R0') for n in (1, 2)}
    if None in R00.values() or R[(ch, 1)]['dE'] is None or R[(ch, 2)]['dE'] is None: pr(f"  {ch}: brak"); continue
    def part(n):
        k = f"n{n}_L1"; Fe, Fc = EA['H']['F_' + k], EB['H']['F_' + k]; u = EA['H'][U[ch] + '_' + k] if U[ch] else 0.0
        return s2 * R00[n] * HA_MHZ + Fe + u - Fc, Fe - Fc
    (x2, i2), (x1, i1) = part(2), part(1); nu = 0.75 * B + x2 - x1
    dd = s2 * (R[(ch, 2)]['dE'] - R[(ch, 1)]['dE']) * HA_MHZ; nun = nu - (i2 - i1) + dd; m = MEAS[ch]
    pr(f"  {ch:3s}: import Darwina F_eng - F_cl 1S {i1 / 1e3:+.4f} GHz, 2S {i2 / 1e3:+.4f} GHz; z dynamiki 1S {GHZ(R[(ch, 1)]['dE']):+.4f}, 2S {GHZ(R[(ch, 2)]['dE']):+.4f} GHz")
    for lab, v in (('import (923)', nu), ('dynamika', nun)):
        pr(f"       {lab:12s}: {v:,.3f} MHz = {2.99792458e11 / v:.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV; wobec Parthey 2011 {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.3f} ueV")
