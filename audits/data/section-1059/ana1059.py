# Audit 1059: rules H1059h, d, c + report (pre-registered in prereg1059.txt).  Written after the prereg and the launch, before results.
# Method of ana1058 (meas / held from ana911, linear k -> 0) at n = 3, L = 5/2; Z from own runs.
import os, math, tarfile, numpy as np
D1059 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1059, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1059; __file__ = os.path.join(D, 'ana1059.py')
O = os.path.join(D, 'out', 'runs'); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); HF = ('F0', 'F1')
nm35 = lambda ch, kt: f"{PRE[ch]}_n3_L5_q10_{kt}"
def raw(arm, nm):
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
def hdr(b):
    hd = [l for l in b.decode().splitlines() if l.startswith('# 871 ')][0].split(); return {k: float(hd[hd.index(k) + 1]) for k in ('M1', 'M2', 'G1', 'G2', 'C', 'MS1', 'MS2')}
def cl(b, n=3, L=2.5):   # classical (derivative) spin-orbit energy of one state, electron and proton parts (as ana1058, n 3, L 5/2)
    h = hdr(b); MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT
    c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT; c2 = (h['G2'] / 2 - 0.5) * h['M1'] / MT + (h['G2'] / 2) * h['M2'] / MT
    f = mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2); return f * h['MS2'] * c2 / h['M2'], f * h['MS1'] * c1 / h['M1']
def ser(arm, ch):
    rs = []
    for kt, v in KT:
        b = raw(arm, nm35(ch, kt))
        if b is None: return None
        rs.append((meas(kt, b.decode().splitlines(), 3, 2.5, v), b))
    r = [a for a, _ in rs]
    if any('Ek' not in a for a in r): return dict(bad=True, rs=r)
    k = [a['k'] for a in r]; f0 = lambda key: np.polyfit(k, [a[key] for a in r], 1)[1]
    nd = [int(l.split()[3]) for _, b in rs for l in b.decode().splitlines() if l.startswith('# 1058 NDIRK')]
    return dict(bad=False, rs=r, b=rs[0][1], E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), held=all(held(a) for a in r), st=[a['st'] for a in r if a['st']], nd=nd)
S = {('Z', 0): ser('Z', 'Z')}
for ch in HF: S[(ch, 5)] = ser('H5', ch); S[(ch, 3)] = ser('H3', ch)
pr("=== per seria (q 10, k -> 0): E0, J0 - n, L0 - 5/2, trzymanie, NDIRK ===")
for (ch, j), g in S.items():
    if g is None: pr(f"  {ch} j {j}/2: brak"); continue
    if g['bad']: pr(f"  {ch} j {j}/2: za malo cykli / STOP {[a['st'] for a in g['rs']]}"); continue
    pr(f"  {ch:3s} j {j}/2: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - 3:+.4e} | L0 - 5/2 {g['L0'] - 2.5:+.3e} | trzymanie {'T' if g['held'] else 'N'} | NDIRK {g.get('nd')}"
       + (f" | {g['st']}" if g['st'] else ''))
bad = [str(k) for k, g in S.items() if g is None or g['bad'] or g['st'] or not g['held'] or (k[0] != 'Z' and abs(g['L0'] - 2.5) >= 1e-3)]
okh = not bad; pr(f"H1059h (15 biegow: 0 STOP, trzymanie, |L0 - 5/2| < 1e-3; zle: {bad if bad else 0}): {'TAK' if okh else 'NIE'}")
pr("=== H1059d: Delta_F / [(25/24) Delta_cl,e + Delta_cl,p] w [0,998; 1,002] ===")
okd = {}; DL = {}
for ch in HF:
    a, b = S[(ch, 5)], S[(ch, 3)]
    if a is None or b is None or a['bad'] or b['bad']: okd[ch] = False; pr(f"  {ch}: brak"); continue
    d = a['E0'] - b['E0']; e5, p5 = cl(a['b']); e3, p3 = cl(b['b']); pred = 25 / 24 * (e5 - e3) + (p5 - p3); DL[ch] = d
    okd[ch] = 0.998 <= d / pred <= 1.002
    pr(f"  {ch}: Delta {MHZ(d):.4f} MHz | pred {MHZ(pred):.4f} MHz (25/24 el. {MHZ(25 / 24 * (e5 - e3)):.4f} + proton {MHZ(p5 - p3):.4f}) | stosunek {d / pred:.6f}"
       f" | per k " + ' / '.join(f"{MHZ(x['Ek'] - y['Ek']):.3f}" for x, y in zip(a['rs'], b['rs'])) + ' MHz')
pr(f"H1059d: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okd.items()) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== H1059c: srodek multipletu (srednie F), x = (E_5/2 - E_Z) / (E_Z - E_3/2) w [2/3 -+ 0,0133] ===")
okc = False
if all(S[k] and not S[k]['bad'] for k in S):
    E5 = (S[('F0', 5)]['E0'] + S[('F1', 5)]['E0']) / 2; E3 = (S[('F0', 3)]['E0'] + S[('F1', 3)]['E0']) / 2; EZ = S[('Z', 0)]['E0']
    x = (E5 - EZ) / (EZ - E3); cen = (6 * E5 + 4 * E3) / 10 - EZ; okc = abs(x - 2 / 3) <= 0.0133
    pr(f"  E_5/2 - E_Z {MHZ(E5 - EZ):+.4f} MHz, E_3/2 - E_Z {MHZ(E3 - EZ):+.4f} MHz, x {x:.5f} (regula 2/3; bez reguly 1); srodek z wagami - E_Z {MHZ(cen):+.4f} MHz"
       f" ({cen / (E5 - E3):+.2e} Delta)")
    for ch in HF:
        a, b = S[(ch, 5)]['E0'] - EZ, S[(ch, 3)]['E0'] - EZ; pr(f"  {ch}: E_5/2 - E_Z {MHZ(a):+.4f}, E_3/2 - E_Z {MHZ(b):+.4f} MHz, x_F {a / -b:.5f}")
pr(f"H1059c: {'TAK' if okc else 'NIE'}")
pr("=== RAPORT: 3D5/2 - 3D3/2 (brak pomiaru; odniesienia teoretyczne) ===")
import mpmath as mp
mp.mp.dps = 40; A_ = 1 / mp.mpf('137.035999177'); MU_ = mp.mpf('1836.15267343') / (1 + mp.mpf('1836.15267343')); AE = mp.mpf('0.00115965218046')
ED = lambda n, j: MU_ / A_**2 * ((1 + A_**2 / (n - (j + mp.mpf(0.5)) + mp.sqrt((j + mp.mpf(0.5))**2 - A_**2))**2) ** mp.mpf(-0.5) - 1)
dirac = float((ED(3, mp.mpf(2.5)) - ED(3, mp.mpf(1.5))) * mp.mpf(HA_MHZ)); diraca = dirac * float(1 + 2 * AE)
if len(DL) == 2:
    m = MHZ((DL['F0'] + DL['F1']) / 2)
    pr(f"  srednia F {m:.4f} MHz = {CM(m):.4f} cm = {MZ2E(m):.5f} ueV; Dirac (mu) {dirac:.4f} MHz, x (1 + 2 a_e) {diraca:.4f} MHz -> {m / diraca - 1:+.3e};"
       f" silnik (Model.md) 1 080,82 MHz -> {m / 1080.82 - 1:+.3e}")
    for ch in HF: v = MHZ(DL[ch]); pr(f"  {ch}: {v:.4f} MHz = {CM(v):.4f} cm = {MZ2E(v):.5f} ueV, wobec Dirac x (1 + 2 a_e) {v / diraca - 1:+.3e}")
pr("=== WERDYKTY ===")
for k, v in (('h', okh), ('d', all(okd.values())), ('c', okc)): pr(f"H1059{k}: {'TAK' if v else 'NIE'}")
