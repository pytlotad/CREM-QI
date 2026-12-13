# Audit 1069: rules H1069h, d, j, e (pre-registered in prereg1069.txt).  Method of ana1068 (meas from ana911, linear k -> 0, rule 1068, mode SPHI)
# with n = 3: 3D5/2 = (L 3, J_r 0) runs H5_*_n3_L6_*, 3D3/2 = (L 2, J_r 1) runs H3_*_n3_L4_*.
import os, math, numpy as np
from mpmath import mp, mpf, sqrt as msqrt
D1069 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1069, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1069; O = os.path.join(D, 'out', 'runs')
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
n = 3; ENG = 1080.82; AE = 1.15965218e-3   # engine prediction (Model.md); a_e only for the report column Dirac x (1 + 2 a_e)
mp.dps = 30; M1 = mpf('1836.15267343'); MUm = M1 / (M1 + 1); Cm = mpf(137); am = 1 / Cm
ES = lambda Jr, L: MUm * Cm ** 2 * ((1 + am ** 2 / (Jr + msqrt(L ** 2 - am ** 2)) ** 2) ** mpf(-0.5) - 1)
PRED = float(ES(0, 3) - ES(1, 2)); PRED2 = float(ES(0, 2) - ES(1, 1))
pr(f"prognoza: kontrola n 2 {PRED2:.8e} Ha (1065: 1,66412862e-6) | n 3 {PRED:.8e} Ha = {MHZ(PRED):.3f} MHz")
def rd(name): return open(os.path.join(O, name + '.txt')).read().splitlines()
def one(lines, Li, k):
    r = meas('x', lines, n, Li, k); h, c, st = load(lines)
    if 'Ek' not in r: return r
    n_ = len(c['t']); k0 = int(0.8 * n_); dJ = h['MS1'] * c['Phi1'][k0:].mean() / (2 * math.pi)
    r['Erule'] = r['D'] + r['mu'] / n ** 3 * dJ; r['dJf'] = dJ; r['h'] = h; return r
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0))
ST = {5: ('H5', 'n3_L6', 3.0), 3: ('H3', 'n3_L4', 2.0)}
def ser(j, ch):
    ar, tg, Li = ST[j]; rs = [one(rd(f'{ar}_P_F_H_{ch}_{tg}_q10_{kt}'), Li, kv) for kt, kv in KT]
    if any('Ek' not in r or r['st'] for r in rs): return dict(bad=True, rs=rs)
    k = [r['k'] for r in rs]; f0 = lambda key: np.polyfit(k, [r[key] for r in rs], 1)[1]
    hd = all(abs(r['Lk'] / Li - 1) <= 1e-2 and abs(r['dr']) < 1e-6 for r in rs) and abs(f0('dL')) <= 3e-4
    return dict(bad=False, rs=rs, Erule=f0('Erule'), E0=f0('Ek'), D0=f0('D'), dJf=f0('dJf'), J0=f0('Jt'), L0=f0('Lk'), dL0=f0('dL'), held=hd, h=rs[0]['h'], Li=Li)
def cl_p(h, L):
    MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT; c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT
    return mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2) * h['MS1'] * c1 / h['M1']
S = {(j, ch): ser(j, ch) for j in (5, 3) for ch in ('F0', 'F1')}
pr('=== per seria (q 10): per bieg Lk, dL, dr, ncyc, STOP; k -> 0: L0, dL0, J0 - 3, dJ_faz ===')
okh = True
for (j, ch), g in S.items():
    for r in g['rs']: pr(f"  {ch} j {j}/2 {r['name']} k {r['k']}: Lk {r.get('Lk', float('nan')):.6f} dL {r.get('dL', float('nan')):+.2e} dr {r.get('dr', float('nan')):+.2e} ncyc {r['ncyc']} Jr {r.get('Jr', float('nan')):.6f} st {r['st']}")
    if g['bad']: okh = False; pr(f"  {ch} j {j}/2: BAD"); continue
    okh &= g['held']
    pr(f"  {ch} j {j}/2: L0 - {g['Li']} {g['L0'] - g['Li']:+.3e} | dL0 {g['dL0']:+.2e} | J0 - 3 {g['J0'] - 3:+.3e} | dJ_faz {g['dJf']:+.3e} | held {'T' if g['held'] else 'N'}")
pr(f"H1069h (GLOWNA H): {'TAK' if okh else 'NIE'}")
pr('=== H1069d (GLOWNA D): Delta_rule / (Dirac + proton) w [0,998; 1,002] ===')
okd = True; DR = {}
for ch in ('F0', 'F1'):
    a, b = S[(5, ch)], S[(3, ch)]
    if a['bad'] or b['bad']: okd = False; pr(f"  {ch}: brak"); continue
    dp = cl_p(a['h'], 3.0) - cl_p(b['h'], 2.0); pred = PRED + dp; dr = a['Erule'] - b['Erule']; DR[ch] = (dr, a['E0'] - b['E0'], a['D0'] - b['D0'], pred)
    ok = abs(dr / pred - 1) <= 2e-3; okd &= ok
    pr(f"  {ch}: Delta_rule {MHZ(dr):.3f} MHz | pred {MHZ(pred):.3f} (el. {MHZ(PRED):.3f} + proton {MHZ(dp):+.3f}) | rule/pred {dr / pred:.6f} {'T' if ok else 'N'}"
       f" | per k " + ' / '.join(f"{MHZ(x['Erule'] - y['Erule']):.2f}" for x, y in zip(a['rs'], b['rs'])) + ' MHz')
pr(f"H1069d: {'TAK' if okd else 'NIE'}")
pr('=== H1069j: srednia F Delta_rule / Dirac w [0,999; 1,001] ===')
okj = len(DR) == 2
if okj:
    m = (DR['F0'][0] + DR['F1'][0]) / 2; okj = abs(m / PRED - 1) <= 1e-3; mm = MHZ(m)
    pr(f"  srednia {mm:.3f} MHz = {CM(mm):.4f} cm = {MZ2E(mm):.5f} ueV | / Dirac {m / PRED:.6f} {'T' if okj else 'N'}")
pr(f"H1069j: {'TAK' if okj else 'NIE'}")
pr('=== H1069e (raport): Delta_E0 i Delta_D wobec prognozy ===')
for ch, (dr, de, dd, pred) in DR.items(): pr(f"  {ch}: Delta_E0 {MHZ(de):.3f} MHz ({de / pred:.6f}) | Delta_D {MHZ(dd):.3f} MHz ({dd / pred:.6f})")
pr('=== RAPORT ===')
if len(DR) == 2:
    pr(f"  Dirac (mu) {MHZ(PRED):.3f} MHz; Dirac x (1 + 2 a_e) {MHZ(PRED) * (1 + 2 * AE):.3f} MHz; silnik {ENG} MHz; pomiaru 3D5/2 - 3D3/2 brak (Model.md)")
    pr(f"  srednia {mm:.3f} MHz: wobec Dirac x (1 + 2 a_e) {(mm / (MHZ(PRED) * (1 + 2 * AE)) - 1):+.3e}, wobec silnika {(mm / ENG - 1):+.3e}")
    for ch in ('F0', 'F1'): v = MHZ(DR[ch][0]); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.4f} cm = {MZ2E(v):.5f} ueV")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('d', okd), ('j', okj)): pr(f"H1069{k}: {'TAK' if v else 'NIE'}")
