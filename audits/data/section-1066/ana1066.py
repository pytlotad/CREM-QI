# Audit 1066: rules H1066h, o, d, p + report (prereg1066.txt).  q 10 from ../section-1065/runs/runs1065.tar.xz, q 30 / 100 from out/runs.
import os, math, tarfile, numpy as np
D1066 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1066, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1066; __file__ = os.path.join(D, 'ana1066.py')
O = os.path.join(D, 'out', 'runs'); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
HAG, SHAG = 10969.045, 0.015; PRED = 1.66412862e-6; PRE = {'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); HF = ('F0', 'F1'); LJ = {3: (2.0, 'L4', 'H3'), 1: (1.0, 'L2', 'H1')}; Q = (10, 30, 100)
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-1065', 'runs', 'runs1065.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and b.startswith(('H3_', 'H1_')): ARC[b[:-4]] = tf.extractfile(m).read()
def raw(name):
    if '_q10_' in name: return ARC.get(name)
    p = os.path.join(O, name + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
def ser(ch, j, q):
    rs = []
    for kt, v in KT:
        b = raw(f"{LJ[j][2]}_{PRE[ch]}_n2_{LJ[j][1]}_q{q}_{kt}")
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), 2, LJ[j][0], v))
    if any('Ek' not in a for a in rs): return dict(bad=True, rs=rs)
    k = [a['k'] for a in rs]; f0 = lambda key: np.polyfit(k, [a[key] for a in rs], 1)[1]
    return dict(bad=False, rs=rs, E0=f0('Ek'), J0=f0('Jt'), D0=f0('D'), L0=f0('Lk'), held=all(held(a) for a in rs), st=[a['st'] for a in rs if a['st']])
S = {(ch, j, q): ser(ch, j, q) for ch in HF for j in (3, 1) for q in Q}
pr("=== per seria (k -> 0) ===")
for (ch, j, q), g in S.items():
    if g is None or g['bad']: pr(f"  {ch} j {j}/2 q {q}: brak / za malo cykli"); continue
    pr(f"  {ch} j {j}/2 q {q:3d}: E0 {g['E0']:+.12e} D0 {g['D0']:+.6e} J0 - 2 {g['J0'] - 2:+.4e} L0 {g['L0']:.6f} held {'T' if g['held'] else 'N'} {g['st'] if g['st'] else ''}")
bad = [k for k in S if k[2] != 10 and (S[k] is None or S[k]['bad'] or S[k]['st'] or not S[k]['held'])]
okh = not bad; pr(f"H1066h (24 biegi q 30 / 100; zle: {bad if bad else 0}): {'TAK' if okh else 'NIE'}")
ok = lambda ch: all(S[(ch, j, q)] and not S[(ch, j, q)]['bad'] for j in (3, 1) for q in Q)
pr("=== H1066o (GLOWNA O): dJ = J0(L 2) - J0(L 1); |dJ(100)| < |dJ(10)| / 3 ===")
oko = {}
for ch in HF:
    if not ok(ch): oko[ch] = False; continue
    dJ = {q: S[(ch, 3, q)]['J0'] - S[(ch, 1, q)]['J0'] for q in Q}; oko[ch] = abs(dJ[100]) < abs(dJ[10]) / 3
    pr(f"  {ch}: dJ q10 {dJ[10]:+.4e} q30 {dJ[30]:+.4e} q100 {dJ[100]:+.4e} -> {'T' if oko[ch] else 'N'}")
pr(f"H1066o: {'TAK' if oko and all(oko.values()) else 'NIE'}")
pr("=== H1066d (GLOWNA D): Delta z E0, q -> 0 liniowo w q (jak lim ana911); raport 1/q -> 0 i D ===")
DL = {}
for ch in HF:
    if not ok(ch): continue
    dE = [S[(ch, 3, q)]['E0'] - S[(ch, 1, q)]['E0'] for q in Q]; dD = [S[(ch, 3, q)]['D0'] - S[(ch, 1, q)]['D0'] for q in Q]
    d0 = np.polyfit(Q, dE, 1)[1]; dinf = np.polyfit([1 / q for q in Q], dE, 1)[1]; DL[ch] = d0
    pr(f"  {ch}: Delta_E0 q10/30/100 " + ' / '.join(f"{MHZ(x):.2f}" for x in dE) + f" MHz | q->0 {MHZ(d0):.3f} ({d0 / PRED:.6f}) | 1/q->0 {MHZ(dinf):.3f} ({dinf / PRED:.6f})"
       f" | Delta_D " + ' / '.join(f"{MHZ(x):.3f}" for x in dD) + ' MHz')
okd = False
if len(DL) == 2: m = (DL['F0'] + DL['F1']) / 2; okd = 0.995 <= m / PRED <= 1.005; pr(f"  srednia F q->0 {m:.6e} Ha, stosunek {m / PRED:.6f}")
pr(f"H1066d: {'TAK' if okd else 'NIE'}")
okp = False
if len(DL) == 2:
    mm = MHZ((DL['F0'] + DL['F1']) / 2); dev = (mm - HAG) / HAG; okp = abs(dev) < 2e-3
    pr(f"  srednia {mm:.3f} MHz = {CM(mm):.5f} cm = {MZ2E(mm):.5f} ueV; {dev:+.3e} vs Hagley-Pipkin 1994")
pr(f"H1066p: {'TAK' if okp else 'NIE'}")
pr("=== WERDYKTY ===")
for k, v in (('h', okh), ('o', bool(oko) and all(oko.values())), ('d', okd), ('p', okp)): pr(f"H1066{k}: {'TAK' if v else 'NIE'}")
