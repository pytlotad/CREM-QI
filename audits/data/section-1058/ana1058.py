# Audit 1058: rules H1058k, s, h, d, c, p + report (pre-registered in prereg1058.txt).  Written after the prereg and the launch, before results.
# Method of ana957 (meas / held from ana911, linear k -> 0); Z from archive 947 B_P_Q_H_Z; K vs 947 B; S vs 955 A.
import os, math, tarfile, numpy as np
D1058 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1058, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1058; __file__ = os.path.join(D, 'ana1058.py')
O = os.path.join(D, 'out', 'runs'); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
HAG, SHAG = 10969.045, 0.015; PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); HF = ('F0', 'F1')
nm32 = lambda ch, kt: f"{PRE[ch]}_n2_L3_q10_{kt}"
ARC = {}
def grab(path, keep):
    with tarfile.open(path, 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and keep(b): ARC[b[:-4]] = tf.extractfile(m).read()
grab(os.path.join(D, '..', 'section-947', 'runs', 'runs947.tar.xz'), lambda b: b.startswith('B_'))
for part in ('runs955_1.tar.xz', 'runs955_2.tar.xz'):
    grab(os.path.join(D, '..', 'section-955', 'runs', part), lambda b: b == 'A_P_F_H_F0_n1_L1_q10_k10.txt')
def raw(arm, nm):
    if arm == 'B': return ARC.get(f'B_{nm}')
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
def hdr(b):
    hd = [l for l in b.decode().splitlines() if l.startswith('# 871 ')][0].split(); return {k: float(hd[hd.index(k) + 1]) for k in ('M1', 'M2', 'G1', 'G2', 'C', 'MS1', 'MS2')}
def cl(b, n=2, L=1.5):   # classical (derivative) spin-orbit energy of one state, electron and proton parts (ana957 dEcl split)
    h = hdr(b); MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT
    c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT; c2 = (h['G2'] / 2 - 0.5) * h['M1'] / MT + (h['G2'] / 2) * h['M2'] / MT
    f = mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2); return f * h['MS2'] * c2 / h['M2'], f * h['MS1'] * c1 / h['M1']
pr("=== H1058k: K (DIRK nieustawione) = 947 B bajtowo; H1058s: S (DIRK 1, bez linii '# 1058') = 955 A bajtowo ===")
kn = nm32('F0', 'k10'); kb = raw('K', kn); okk = kb is not None and kb == raw('B', kn)
sb = raw('S', 'P_F_H_F0_n1_L1_q10_k10'); sa = ARC.get('A_P_F_H_F0_n1_L1_q10_k10')
oks = sb is not None and sa is not None and b'\n'.join(l for l in sb.split(b'\n') if not l.startswith(b'# 1058')) == sa
pr(f"  K: {'IDENT' if okk else 'ROZNE / brak'} | S: {'IDENT' if oks else 'ROZNE / brak'}")
pr(f"H1058k: {'TAK' if okk else 'NIE'}"); pr(f"H1058s: {'TAK' if oks else 'NIE'}")
def ser(arm, ch):
    rs = []
    for kt, v in KT:
        b = raw(arm, nm32(ch, kt))
        if b is None: return None
        rs.append((meas(kt, b.decode().splitlines(), 2, 1.5, v), b))
    r = [a for a, _ in rs]
    if any('Ek' not in a for a in r): return dict(bad=True, rs=r)
    k = [a['k'] for a in r]; f0 = lambda key: np.polyfit(k, [a[key] for a in r], 1)[1]
    nd = [int(l.split()[3]) for _, b in rs for l in b.decode().splitlines() if l.startswith('# 1058 NDIRK')]
    return dict(bad=False, rs=r, b=rs[0][1], E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), held=all(held(a) for a in r), st=[a['st'] for a in r if a['st']], nd=nd)
S = {('Z', 0): ser('B', 'Z')}
for ch in HF: S[(ch, 3)] = ser('H3', ch); S[(ch, 1)] = ser('H1', ch)
pr("=== per seria (q 10, k -> 0): E0, J0 - n, L0 - 3/2, trzymanie, NDIRK ===")
for (ch, j), g in S.items():
    if g is None: pr(f"  {ch} j {j}/2: brak"); continue
    if g['bad']: pr(f"  {ch} j {j}/2: za malo cykli / STOP {[a['st'] for a in g['rs']]}"); continue
    pr(f"  {ch:3s} j {j}/2: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - 2:+.4e} | L0 - 3/2 {g['L0'] - 1.5:+.3e} | trzymanie {'T' if g['held'] else 'N'} | NDIRK {g.get('nd')}"
       + (f" | {g['st']}" if g['st'] else ''))
bad = [f'{ch} j {j}/2' for ch in HF for j in (3, 1) if S[(ch, j)] is None or S[(ch, j)]['bad'] or S[(ch, j)]['st'] or not S[(ch, j)]['held']]
okh = not bad; pr(f"H1058h (0 STOP, trzymanie, 12 biegow; zle: {bad if bad else 0}): {'TAK' if okh else 'NIE'}")
pr("=== H1058d: Delta_F / [(9/8) Delta_cl,e + Delta_cl,p] w [0,998; 1,002] ===")
okd = {}; DL = {}
for ch in HF:
    a, b = S[(ch, 3)], S[(ch, 1)]
    if a is None or b is None or a['bad'] or b['bad']: okd[ch] = False; pr(f"  {ch}: brak"); continue
    d = a['E0'] - b['E0']; e3, p3 = cl(a['b']); e1, p1 = cl(b['b']); pred = 9 / 8 * (e3 - e1) + (p3 - p1); DL[ch] = d
    okd[ch] = 0.998 <= d / pred <= 1.002
    pr(f"  {ch}: Delta {MHZ(d):.3f} MHz | pred {MHZ(pred):.3f} MHz (9/8 el. {MHZ(9 / 8 * (e3 - e1)):.3f} + proton {MHZ(p3 - p1):.3f}) | stosunek {d / pred:.6f}"
       f" | per k " + ' / '.join(f"{MHZ(x['Ek'] - y['Ek']):.2f}" for x, y in zip(a['rs'], b['rs'])) + ' MHz')
pr(f"H1058d: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okd.items()) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== H1058c: srodek multipletu (srednie F), x = (E_3/2 - E_Z) / (E_Z - E_1/2) w [0,49; 0,51] ===")
okc = False
if all(S[k] and not S[k]['bad'] for k in S):
    E3 = (S[('F0', 3)]['E0'] + S[('F1', 3)]['E0']) / 2; E1 = (S[('F0', 1)]['E0'] + S[('F1', 1)]['E0']) / 2; EZ = S[('Z', 0)]['E0']
    x = (E3 - EZ) / (EZ - E1); cen = (4 * E3 + 2 * E1) / 6 - EZ; okc = 0.49 <= x <= 0.51
    pr(f"  E_3/2 - E_Z {MHZ(E3 - EZ):+.3f} MHz, E_1/2 - E_Z {MHZ(E1 - EZ):+.3f} MHz, x {x:.5f} (QM 0,5; 957: 1); srodek z wagami - E_Z {MHZ(cen):+.3f} MHz"
       f" ({cen / (E3 - E1):+.2e} Delta)")
    for ch in HF:
        a, b = S[(ch, 3)]['E0'] - EZ, S[(ch, 1)]['E0'] - EZ; pr(f"  {ch}: E_3/2 - E_Z {MHZ(a):+.3f}, E_1/2 - E_Z {MHZ(b):+.3f} MHz, x_F {a / -b:.5f}")
pr(f"H1058c: {'TAK' if okc else 'NIE'}")
pr("=== H1058p: srednia F wobec Hagley i Pipkin 1994 ===")
okp = False
if len(DL) == 2:
    m = MHZ((DL['F0'] + DL['F1']) / 2); dev = (m - HAG) / HAG; okp = abs(dev) < 2e-3
    pr(f"  srednia {m:.3f} MHz = {CM(m):.5f} cm = {MZ2E(m):.5f} ueV; {dev:+.3e} = {MZ2E(m - HAG):+.4f} ueV = {(m - HAG) / SHAG:+.1f} sigma (957: 10 959,062, -9,1e-4)")
    for ch in HF: v = MHZ(DL[ch]); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.5f} cm = {MZ2E(v):.5f} ueV, {(v - HAG) / HAG:+.3e}")
pr(f"H1058p: {'TAK' if okp else 'NIE'}")
pr("=== WERDYKTY ===")
for k, v in (('k', okk), ('s', oks), ('h', okh), ('d', all(okd.values())), ('c', okc), ('p', okp)): pr(f"H1058{k}: {'TAK' if v else 'NIE'}")
