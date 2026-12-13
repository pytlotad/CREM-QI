# Audit 1065: rules H1065k, h, u, d, c, p + report (pre-registered in prereg1065.txt).  Method of ana1058 (meas / held from ana911, linear k -> 0);
# Z from archive 947 B_P_Q_H_Z; K vs 947 B.  States: j 3/2 = (n 2, L 2), j 1/2 = (n 2, L 1).
import os, math, tarfile, numpy as np
D1065 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1065, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1065; __file__ = os.path.join(D, 'ana1065.py')
O = os.path.join(D, 'out', 'runs'); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
HAG, SHAG = 10969.045, 0.015; PRED = 1.66412862e-6; PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); HF = ('F0', 'F1'); LJ = {3: (2.0, 'L4'), 1: (1.0, 'L2'), 0: (1.5, 'L3')}
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-947', 'runs', 'runs947.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and b.startswith('B_'): ARC[b[:-4]] = tf.extractfile(m).read()
def nm(ch, j, kt): return f"{PRE[ch]}_n2_{LJ[j][1]}_q10_{kt}"
def raw(arm, name):
    if arm == 'B': return ARC.get(f'B_{name}')
    p = os.path.join(O, f"{arm}_{name}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
pr("=== H1065k: K (SPHI nieustawione) = 947 B bajtowo ===")
kn = nm('F0', 0, 'k10'); kb = raw('K', kn); okk = kb is not None and kb == raw('B', kn); pr(f"  K: {'IDENT' if okk else 'ROZNE / brak'}"); pr(f"H1065k: {'TAK' if okk else 'NIE'}")
def extra(b):
    h, c, st = load(b.decode().splitlines()); n_ = len(c['t']); k0 = int(0.8 * n_)
    return dict(Jr=c['Jr'][k0:].mean() if n_ else float('nan'), nT=c['nT'][k0:].mean() if n_ else float('nan'))
def ser(arm, ch, j):
    rs = []
    for kt, v in KT:
        b = raw(arm, nm(ch, j, kt))
        if b is None: return None
        rs.append((meas(kt, b.decode().splitlines(), 2, LJ[j][0], v), b))
    r = [a for a, _ in rs]
    if any('Ek' not in a for a in r): return dict(bad=True, rs=r)
    k = [a['k'] for a in r]; f0 = lambda key: np.polyfit(k, [a[key] for a in r], 1)[1]
    return dict(bad=False, rs=r, b=rs[0][1], E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), held=all(held(a) for a in r), st=[a['st'] for a in r if a['st']], ex=[extra(b) for _, b in rs])
S = {('Z', 0): ser('B', 'Z', 0)}
for ch in HF: S[(ch, 3)] = ser('H3', ch, 3); S[(ch, 1)] = ser('H1', ch, 1)
pr("=== per seria (q 10, k -> 0): E0, J0 - n, L0 - L, trzymanie, Jr i zdarzenia MAS na cykl (k 0,5 / 1 / 2) ===")
for (ch, j), g in S.items():
    if g is None: pr(f"  {ch} j {j}/2: brak"); continue
    if g['bad']: pr(f"  {ch} j {j}/2: za malo cykli / STOP {[a['st'] for a in g['rs']]}"); continue
    pr(f"  {ch:3s} j {j}/2: E0 {g['E0']:+.12e} | J0 - 2 {g['J0'] - 2:+.4e} | L0 - {LJ[j][0]} {g['L0'] - LJ[j][0]:+.3e} | trzymanie {'T' if g['held'] else 'N'}"
       f" | held per k {[held(a) for a in g['rs']]} | Jr {[round(e['Jr'], 6) for e in g.get('ex', [])]} | nT {[round(e['nT'], 3) for e in g.get('ex', [])]}" + (f" | {g['st']}" if g['st'] else ''))
    for a in g['rs']: pr(f"      {a['name']}: Lk {a['Lk']:.6f} dL {a['dL']:+.2e} dr {a['dr']:+.2e} ncyc {a['ncyc']} st {a['st']}")
bad = [f'{ch} j {j}/2' for ch in HF for j in (3, 1) if S[(ch, j)] is None or S[(ch, j)]['bad'] or S[(ch, j)]['st'] or not S[(ch, j)]['held']]
okh = not bad; pr(f"H1065h (GLOWNA H; 0 STOP, held, 12 biegow; zle: {bad if bad else 0}): {'TAK' if okh else 'NIE'}")
pr("=== H1065u: kontrola C (SPHI 0, k 1): NIE held przy L = 2 / 1 w >= 3/4 ===")
nu = 0
for ch in HF:
    for j, ar in ((3, 'C3'), (1, 'C1')):
        b = raw(ar, nm(ch, j, 'k10'))
        if b is None: pr(f"  {ar} {ch}: brak"); continue
        a = meas('k10', b.decode().splitlines(), 2, LJ[j][0], 1.0); hh = held(a); nu += not hh; e = extra(b)
        pr(f"  {ar} {ch}: held {hh} | Lk {a.get('Lk', float('nan')):.6f} dL {a.get('dL', float('nan')):+.2e} Jr {e['Jr']:.6f} nT {e['nT']:.3f} st {a['st']}")
oku = nu >= 3; pr(f"H1065u: {nu}/4 nie held -> {'TAK' if oku else 'NIE'}")
pr("=== H1065d (GLOWNA D): srednia F Delta / 1,66412862e-6 Ha w [0,998; 1,002] ===")
DL = {}
for ch in HF:
    a, b = S[(ch, 3)], S[(ch, 1)]
    if a is None or b is None or a['bad'] or b['bad']: pr(f"  {ch}: brak"); continue
    DL[ch] = a['E0'] - b['E0']
    pr(f"  {ch}: Delta {DL[ch]:.6e} Ha = {MHZ(DL[ch]):.3f} MHz (stosunek {DL[ch] / PRED:.6f}) | per k " + ' / '.join(f"{MHZ(x['Ek'] - y['Ek']):.2f}" for x, y in zip(a['rs'], b['rs'])) + ' MHz')
okd = False
if len(DL) == 2: m = (DL['F0'] + DL['F1']) / 2; okd = 0.998 <= m / PRED <= 1.002; pr(f"  srednia F {m:.6e} Ha, stosunek {m / PRED:.6f}")
pr(f"H1065d: {'TAK' if okd else 'NIE'}")
pr("=== H1065c: x = (E_3/2 - E_Z) / (E_Z - E_1/2) (srednie F) w [0,49; 0,51] ===")
okc = False
if all(S[k] and not S[k]['bad'] for k in S):
    E3 = (S[('F0', 3)]['E0'] + S[('F1', 3)]['E0']) / 2; E1 = (S[('F0', 1)]['E0'] + S[('F1', 1)]['E0']) / 2; EZ = S[('Z', 0)]['E0']
    x = (E3 - EZ) / (EZ - E1); okc = 0.49 <= x <= 0.51
    pr(f"  E_3/2 - E_Z {MHZ(E3 - EZ):+.3f} MHz, E_1/2 - E_Z {MHZ(E1 - EZ):+.3f} MHz, x {x:.5f} (prognoza 0,499988)")
pr(f"H1065c: {'TAK' if okc else 'NIE'}")
pr("=== H1065p: srednia F wobec Hagley i Pipkin 1994 ===")
okp = False
if len(DL) == 2:
    mm = MHZ((DL['F0'] + DL['F1']) / 2); dev = (mm - HAG) / HAG; okp = abs(dev) < 2e-3
    pr(f"  srednia {mm:.3f} MHz = {CM(mm):.5f} cm = {MZ2E(mm):.5f} ueV; {dev:+.3e} = {MZ2E(mm - HAG):+.4f} ueV = {(mm - HAG) / SHAG:+.1f} sigma (1058: 10 963,445)")
    for ch in HF: v = MHZ(DL[ch]); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.5f} cm = {MZ2E(v):.5f} ueV, {(v - HAG) / HAG:+.3e}")
pr(f"H1065p: {'TAK' if okp else 'NIE'}")
pr("=== WERDYKTY ===")
for k, v in (('k', okk), ('h', okh), ('u', oku), ('d', okd), ('c', okc), ('p', okp)): pr(f"H1065{k}: {'TAK' if v else 'NIE'}")
