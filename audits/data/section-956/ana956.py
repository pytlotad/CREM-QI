# Audit 956: rules H956b, h, c, s, p + report (pre-registered in prereg956.txt).  Written after the prereg, before the results.
# j 3/2 (hydrogen Z / F0 / F1 q 10, Ps p-Ps / o-Ps k 1) from archive 947 (B_, P0_); new: out/runs K_, J_ (j 1/2 q 10), Q3_ / Q1_ (q 30 / 100 k 1), PA_ / PJ_ (Ps).
# Per series: E0, J0, L0 = linear k -> 0 (k 0.5 / 1 / 2) of meas (ana911, n 2, L 3/2).  Delta_F = E0(j 3/2) - E0(j 1/2).
import os, math, tarfile, numpy as np
D956 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D956, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D956; __file__ = os.path.join(D, 'ana956.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; UEV = lambda x: s2 * x * HA_EV * 1e6; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
HAG = 10969.045; PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); HF = ('F0', 'F1')
nmof = lambda ch, q, kt: f"{PRE[ch]}_n2_L3_q{q}_{kt}"
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-947', 'runs', 'runs947.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and (b.startswith('B_') or b.startswith('P0_')): ARC[b[:-4]] = tf.extractfile(m).read()
def raw(arm, nm):
    if arm in ('B', 'P0'): return ARC.get(f'{arm}_{nm}')
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
def hdr(b):
    hd = [l for l in b.decode().splitlines() if l.startswith('# 871 ')][0].split(); return {k: float(hd[hd.index(k) + 1]) for k in ('M1', 'M2', 'G1', 'G2', 'C', 'MS1', 'MS2')}
def dEcl(b, n=2, L=1.5):
    h = hdr(b); MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT
    c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT; c2 = (h['G2'] / 2 - 0.5) * h['M1'] / MT + (h['G2'] / 2) * h['M2'] / MT
    return mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2) * (h['MS1'] * c1 / h['M1'] + h['MS2'] * c2 / h['M2'])
pr("=== H956b: K (947 B F=0 q 10 k 1, j 3/2) = archiwum 947 bajtowo ===")
kn = nmof('F0', 10, 'k10'); kb = raw('K', kn); okb = kb is not None and kb == raw('B', kn)
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H956b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def one(arm, ch, q, kt, v):
    b = raw(arm, nmof(ch, q, kt))
    return None if b is None else (meas(kt, b.decode().splitlines(), 2, 1.5, v), b)
def ser(arms, ch):
    rs = []
    for kt, v in KT:
        x = None
        for arm in arms:
            x = one(arm, ch, 10, kt, v)
            if x is not None: break
        if x is None: return None
        rs.append(x)
    r = [a for a, _ in rs]
    if any('Ek' not in a for a in r): return dict(bad=True, rs=r)
    k = [a['k'] for a in r]; f0 = lambda key: np.polyfit(k, [a[key] for a in r], 1)[1]
    return dict(bad=False, rs=r, b=rs[0][1], E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), held=all(held(a) for a in r), st=[a['st'] for a in r if a['st']])
S = {('Z', 3): ser(('B',), 'Z')}
for ch in HF: S[(ch, 3)] = ser(('B',), ch); S[(ch, 1)] = ser(('J',), ch)
S[('oPs', 3)] = ser(('PA', 'P0'), 'oPs'); S[('oPs', 1)] = ser(('PJ',), 'oPs')
pr("=== per seria (q 10, k -> 0): E0, J0 - n, L0 - 3/2; trzymanie; per k Ek ===")
for (ch, j), g in S.items():
    if g is None: pr(f"  {ch} j {j}/2: brak"); continue
    if g['bad']: pr(f"  {ch} j {j}/2: za malo cykli / STOP {[a['st'] for a in g['rs']]}"); continue
    pr(f"  {ch:3s} j {j}/2: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - 2:+.4e} | L0 - 3/2 {g['L0'] - 1.5:+.3e} | trzymanie {'T' if g['held'] else 'N'}" + (f" | {g['st']}" if g['st'] else ''))
pr("=== H956h: 0 STOP i trzymanie w nowych biegach wodoru (J 6, Q 8) ===")
bad = []
for ch in HF:
    g = S[(ch, 1)]
    if g is None or g['bad'] or g['st'] or not g['held']: bad.append(f'J {ch}')
QR = {}
for q in (30, 100):
    for ch in HF:
        for arm in ('Q3', 'Q1'):
            x = one(arm, ch, q, 'k10', 1.0); QR[(arm, ch, q)] = x[0] if x else None
            if x is None or 'Ek' not in x[0] or x[0]['st'] or not held(x[0]): bad.append(f'{arm} {ch} q {q}')
okh = not bad; pr(f"  zle: {bad if bad else 0}"); pr(f"H956h: {'TAK' if okh else 'NIE'}")
DL, DC = {}, {}
for ch in HF + ('oPs',):
    a, b = S[(ch, 3)], S[(ch, 1)]
    DL[ch] = None if a is None or b is None or a['bad'] or b['bad'] else a['E0'] - b['E0']
    DC[ch] = None if a is None or b is None or a['bad'] or b['bad'] else dEcl(a['b']) - dEcl(b['b'])
pr("=== H956c: Delta_F / Delta_cl w [0,98; 1,02] (F=0, F=1) ===")
okc = {ch: DL[ch] is not None and 0.98 <= DL[ch] / DC[ch] <= 1.02 for ch in HF}
for ch in HF:
    if DL[ch] is None: pr(f"  {ch}: brak"); continue
    pr(f"  {ch}: Delta {MHZ(DL[ch]):.3f} MHz | Delta_cl {MHZ(DC[ch]):.3f} MHz | Delta / Delta_cl {DL[ch] / DC[ch]:.5f}"
       + " | per k " + ' / '.join(f"{MHZ(x['Ek'] - y['Ek']):.2f}" for x, y in zip(S[(ch, 3)]['rs'], S[(ch, 1)]['rs'])) + ' MHz')
pr(f"H956c: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okc.items()) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
pr("=== H956s (GLOWNA S, L4 stopien 1): Delta_F > 0 i Delta_F / Hagley 1994 w [0,5; 2] (F=0, F=1) ===")
oks = {}
for ch in HF:
    if DL[ch] is None: oks[ch] = False; pr(f"  {ch}: brak"); continue
    d = MHZ(DL[ch]); oks[ch] = d > 0 and 0.5 <= d / HAG <= 2
    pr(f"  {ch}: Delta(2P3/2 - 2P1/2) {d:.3f} MHz = {CM(d):.4f} cm = {MZ2E(d):.4f} ueV | wobec Hagley i Pipkin 1994 {HAG} MHz: {d - HAG:+.3f} MHz = {d / HAG - 1:+.4e} = {MZ2E(d - HAG):+.4f} ueV | Delta / Hagley {d / HAG:.5f}")
pr(f"H956s (GLOWNA S): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== H956p (L4 stopien 2): |srednia(Delta_F0, Delta_F1) / Hagley - 1| <= 1e-3 ===")
okp = False
if None not in (DL['F0'], DL['F1']):
    m = (MHZ(DL['F0']) + MHZ(DL['F1'])) / 2; okp = abs(m / HAG - 1) <= 1e-3
    pr(f"  srednia {m:.3f} MHz = {CM(m):.4f} cm = {MZ2E(m):.4f} ueV | wobec Hagley {m - HAG:+.3f} MHz = {m / HAG - 1:+.4e} = {MZ2E(m - HAG):+.4f} ueV | x 9/8 {m * 9 / 8:.3f} MHz ({m * 9 / 8 / HAG - 1:+.3e})")
pr(f"H956p (L4 stopien 2): {'TAK' if okp else 'NIE'}")
pr("=== RAPORT: Delta_F1 - Delta_F0 (orbitalna czesc protonu) wobec Delta_cl; srodek wobec Z ===")
if None not in (DL['F0'], DL['F1']):
    pr(f"  Delta_F1 - Delta_F0 {MHZ(DL['F1'] - DL['F0']):+.3f} MHz wobec cl {MHZ(DC['F1'] - DC['F0']):+.3f} MHz")
    z = S[('Z', 3)]
    if z and not z['bad']:
        for ch in HF:
            e3, e1 = MHZ(S[(ch, 3)]['E0'] - z['E0']), MHZ(S[(ch, 1)]['E0'] - z['E0'])
            pr(f"  {ch}: E(j 3/2) - E_Z {e3:+.3f} MHz, E(j 1/2) - E_Z {e1:+.3f} MHz | srodek z wagami 2j + 1 (4 E3 + 2 E1) / 6 - E_Z {(4 * e3 + 2 * e1) / 6:+.3f} MHz"
               f" | kwantowo +Delta/3 {HAG / 3:+.3f} / -2 Delta/3 {-2 * HAG / 3:+.3f} MHz; srednia arytm. - E_Z {(e3 + e1) / 2:+.3f} MHz")
pr("=== RAPORT: zaleznosc od q przy k 1 (Delta_q = E(j 3/2) - E(j 1/2), bez granicy k -> 0) ===")
for ch in HF:
    a, b = S[(ch, 3)], S[(ch, 1)]; row = []
    if a and b and not a['bad'] and not b['bad']: row.append(f"q 10 {MHZ(a['rs'][1]['Ek'] - b['rs'][1]['Ek']):.3f}")
    for q in (30, 100):
        x, y = QR[('Q3', ch, q)], QR[('Q1', ch, q)]
        row.append(f"q {q} " + ('brak' if x is None or y is None or 'Ek' not in x or 'Ek' not in y else f"{MHZ(x['Ek'] - y['Ek']):.3f}"))
    pr(f"  {ch}: " + ' | '.join(row) + ' MHz')
pr("=== RAPORT Ps (q 10): o-Ps (+1/2, +1/2) - (-1/2, -1/2) wobec Delta_cl; p-Ps odwrocony wobec p-Ps 947 P0 (k 1) ===")
if DL['oPs'] is not None:
    d = MHZ(DL['oPs']); pr(f"  o-Ps: Delta {d:.3f} MHz = {MZ2E(d):.4f} ueV | Delta_cl {MHZ(DC['oPs']):.3f} MHz | Delta / Delta_cl {DL['oPs'] / DC['oPs']:.5f} | L0 {S[('oPs', 3)]['L0']:.5f} / {S[('oPs', 1)]['L0']:.5f} | trzymanie {'T' if S[('oPs', 3)]['held'] and S[('oPs', 1)]['held'] else 'N'}")
else: pr("  o-Ps: brak")
x, y = one('PJ', 'pPs', 10, 'k10', 1.0), one('P0', 'pPs', 10, 'k10', 1.0)
if x and y and 'Ek' in x[0] and 'Ek' in y[0]: pr(f"  p-Ps: E(odwrocony) - E(947) {MHZ(x[0]['Ek'] - y[0]['Ek']):+.6f} MHz | dEcl {MHZ(dEcl(x[1]) - dEcl(y[1])):+.6f} MHz | trzymanie {'T' if held(x[0]) else 'N'}")
else: pr("  p-Ps: brak")
