# Audit 957: rules H957b, h, r, c, p + report (pre-registered in prereg957.txt).  Written after the prereg, before the results.
# 956 reference recomputed from archives (947 B_ j 3/2, 956 J_ j 1/2); 957: out/runs H3_ / H1_ (SOQ 1), P3_ / P1_ (o-Ps), K_, S_.
import os, math, tarfile, numpy as np
D957 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D957, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D957; __file__ = os.path.join(D, 'ana957.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
HAG = 10969.045; PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'oPs': 'P_P_P_oPs'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); HF = ('F0', 'F1')
nm32 = lambda ch, kt: f"{PRE[ch]}_n2_L3_q10_{kt}"
ARC = {}
def grab(path, keep):
    with tarfile.open(path, 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and keep(b): ARC[b[:-4]] = tf.extractfile(m).read()
grab(os.path.join(D, '..', 'section-947', 'runs', 'runs947.tar.xz'), lambda b: b.startswith('B_'))
grab(os.path.join(D, '..', 'section-956', 'runs', 'runs956.tar.xz'), lambda b: b.startswith('J_'))
grab(os.path.join(D, '..', 'section-955', 'runs', 'runs955_1.tar.xz'), lambda b: b == 'A_P_F_H_F0_n1_L1_q10_k10.txt')
grab(os.path.join(D, '..', 'section-955', 'runs', 'runs955_2.tar.xz'), lambda b: b == 'A_P_F_H_F0_n1_L1_q10_k10.txt')
def raw(arm, nm):
    if arm in ('B', 'J'): return ARC.get(f'{arm}_{nm}')
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
def hdr(b):
    hd = [l for l in b.decode().splitlines() if l.startswith('# 871 ')][0].split(); return {k: float(hd[hd.index(k) + 1]) for k in ('M1', 'M2', 'G1', 'G2', 'C', 'MS1', 'MS2')}
def dEcl(b, n=2, L=1.5):
    h = hdr(b); MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT
    c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT; c2 = (h['G2'] / 2 - 0.5) * h['M1'] / MT + (h['G2'] / 2) * h['M2'] / MT
    return mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2) * (h['MS1'] * c1 / h['M1'] + h['MS2'] * c2 / h['M2'])
FQ = 9 / 8
pr("=== H957b: K (947 B F=0 q 10 k 1, bez SOQ) = 947 bajtowo; S (955 A F=0 1S q 10 k 1 + SOQ 1, bez linii '# 957') = 955 ===")
kn = nm32('F0', 'k10'); kb = raw('K', kn); ok1 = kb is not None and kb == raw('B', kn)
sb = raw('S', 'P_F_H_F0_n1_L1_q10_k10'); sa = ARC.get('A_P_F_H_F0_n1_L1_q10_k10')
ok2 = sb is not None and sa is not None and b'\n'.join(l for l in sb.split(b'\n') if not l.startswith(b'# 957')) == sa
pr(f"  K: {'IDENT' if ok1 else 'ROZNE / brak'} | S: {'IDENT' if ok2 else 'ROZNE / brak'}"); okb = ok1 and ok2; pr(f"H957b: {'TAK' if okb else 'NIE'} ({int(ok1) + int(ok2)} / 2)")
def ser(arm, ch):
    rs = []
    for kt, v in KT:
        b = raw(arm, nm32(ch, kt))
        if b is None: return None
        rs.append((meas(kt, b.decode().splitlines(), 2, 1.5, v), b))
    r = [a for a, _ in rs]
    if any('Ek' not in a for a in r): return dict(bad=True, rs=r)
    k = [a['k'] for a in r]; f0 = lambda key: np.polyfit(k, [a[key] for a in r], 1)[1]
    return dict(bad=False, rs=r, b=rs[0][1], E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), held=all(held(a) for a in r), st=[a['st'] for a in r if a['st']])
S = {('956', 'Z', 3): ser('B', 'Z')}
for ch in HF: S[('956', ch, 3)] = ser('B', ch); S[('956', ch, 1)] = ser('J', ch); S[('957', ch, 3)] = ser('H3', ch); S[('957', ch, 1)] = ser('H1', ch)
S[('957', 'oPs', 3)] = ser('P3', 'oPs'); S[('957', 'oPs', 1)] = ser('P1', 'oPs')
pr("=== per seria (q 10, k -> 0): E0, J0 - n, L0 - 3/2; trzymanie ===")
for (au, ch, j), g in S.items():
    if g is None: pr(f"  {au} {ch} j {j}/2: brak"); continue
    if g['bad']: pr(f"  {au} {ch} j {j}/2: za malo cykli / STOP {[a['st'] for a in g['rs']]}"); continue
    pr(f"  {au} {ch:3s} j {j}/2: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - 2:+.4e} | L0 - 3/2 {g['L0'] - 1.5:+.3e} | trzymanie {'T' if g['held'] else 'N'}" + (f" | {g['st']}" if g['st'] else ''))
pr("=== H957h: 0 STOP i trzymanie w 12 biegach H ===")
bad = [f'{ch} j {j}/2' for ch in HF for j in (3, 1) if S[('957', ch, j)] is None or S[('957', ch, j)]['bad'] or S[('957', ch, j)]['st'] or not S[('957', ch, j)]['held']]
okh = not bad; pr(f"  zle: {bad if bad else 0}"); pr(f"H957h: {'TAK' if okh else 'NIE'}")
def delta(au, ch):
    a, b = S.get((au, ch, 3)), S.get((au, ch, 1))
    if a is None or b is None or a['bad'] or b['bad']: return None, None
    return a['E0'] - b['E0'], dEcl(a['b']) - dEcl(b['b'])
DL = {(au, ch): delta(au, ch) for au in ('956', '957') for ch in HF + ('oPs',) if (au, ch, 3) in S}
pr("=== H957r: r_F = Delta(957) / Delta(956) w [1,1240; 1,1260] ===")
okr = {}
for ch in HF:
    a, b = DL[('957', ch)][0], DL[('956', ch)][0]
    okr[ch] = a is not None and b is not None and 1.124 <= a / b <= 1.126
    pr(f"  {ch}: " + ('brak' if a is None or b is None else f"Delta 956 {MHZ(b):.3f} MHz, 957 {MHZ(a):.3f} MHz, r {a / b:.6f}"))
pr(f"H957r: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okr.items()) + f" -> {'TAK' if all(okr.values()) else 'NIE'}")
pr("=== H957c: Delta_F / (9/8 Delta_cl) w [0,98; 1,02] ===")
okc = {}
for ch in HF:
    d, c = DL[('957', ch)]; okc[ch] = d is not None and 0.98 <= d / (FQ * c) <= 1.02
    if d is None: pr(f"  {ch}: brak"); continue
    pr(f"  {ch}: Delta {MHZ(d):.3f} MHz | 9/8 Delta_cl {MHZ(FQ * c):.3f} MHz | stosunek {d / (FQ * c):.5f} | per k " + ' / '.join(f"{MHZ(x['Ek'] - y['Ek']):.2f}" for x, y in zip(S[('957', ch, 3)]['rs'], S[('957', ch, 1)]['rs'])) + ' MHz')
pr(f"H957c: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okc.items()) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
pr("=== H957p (GLOWNA P, L4 stopien 2): Delta_F > 0 i |srednia / Hagley 1994 - 1| <= 2e-3 ===")
okp = False
for ch in HF:
    d = DL[('957', ch)][0]
    if d is not None: d = MHZ(d); pr(f"  {ch}: Delta(2P3/2 - 2P1/2) {d:.3f} MHz = {CM(d):.4f} cm = {MZ2E(d):.4f} ueV | wobec Hagley i Pipkin 1994 {HAG}: {d - HAG:+.3f} MHz = {d / HAG - 1:+.4e} = {MZ2E(d - HAG):+.4f} ueV")
if None not in (DL[('957', 'F0')][0], DL[('957', 'F1')][0]):
    d0, d1 = MHZ(DL[('957', 'F0')][0]), MHZ(DL[('957', 'F1')][0]); m = (d0 + d1) / 2; okp = d0 > 0 and d1 > 0 and abs(m / HAG - 1) <= 2e-3
    pr(f"  srednia {m:.3f} MHz = {CM(m):.4f} cm = {MZ2E(m):.4f} ueV | wobec Hagley {m - HAG:+.3f} MHz = {m / HAG - 1:+.4e} = {MZ2E(m - HAG):+.4f} ueV")
pr(f"H957p (GLOWNA P): {'TAK' if okp else 'NIE'}")
pr("=== RAPORT: F1 - F0; srodek wobec Z (947 B) ===")
z = S[('956', 'Z', 3)]
if None not in (DL[('957', 'F0')][0], DL[('957', 'F1')][0]) and z and not z['bad']:
    pr(f"  Delta_F1 - Delta_F0 {MHZ(DL[('957', 'F1')][0] - DL[('957', 'F0')][0]):+.3f} MHz wobec 9/8 cl {MHZ(FQ * (DL[('957', 'F1')][1] - DL[('957', 'F0')][1])):+.3f} MHz")
    for ch in HF:
        e3, e1 = MHZ(S[('957', ch, 3)]['E0'] - z['E0']), MHZ(S[('957', ch, 1)]['E0'] - z['E0']); d = e3 - e1
        pr(f"  {ch}: E(j 3/2) - E_Z {e3:+.3f}, E(j 1/2) - E_Z {e1:+.3f} MHz | kwantowo +Delta/3 {d / 3:+.3f} / -2 Delta/3 {-2 * d / 3:+.3f} | srodek wag 2j + 1 - E_Z {(4 * e3 + 2 * e1) / 6:+.3f} MHz")
pr("=== RAPORT Ps (q 10, SOQ 1): o-Ps (+1/2, +1/2) - (-1/2, -1/2) wobec 9/8 Delta_cl ===")
d, c = DL[('957', 'oPs')]
if d is not None: pr(f"  o-Ps: Delta {MHZ(d):.3f} MHz = {MZ2E(MHZ(d)):.4f} ueV | 9/8 Delta_cl {MHZ(FQ * c):.3f} MHz | stosunek {d / (FQ * c):.5f} | trzymanie {'T' if S[('957', 'oPs', 3)]['held'] and S[('957', 'oPs', 1)]['held'] else 'N'}")
else: pr("  o-Ps: brak")
