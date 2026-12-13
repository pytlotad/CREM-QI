# Audit 1068: level readout rule E_rule = D + (mu/n^3) dJ_phase.  Archives 1058, 1065, 1066.  See prereg1068.txt.
import os, math, tarfile, numpy as np
D1068 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1068, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1068
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6; CM = lambda v: 29979.2458 / v
HAG, HAG2 = 10969.045, 9911.200; PRED = 1.66412862e-6; n = 2
ARC = {}
for sec, f in (('1058', 'runs1058.tar.xz'), ('1065', 'runs1065.tar.xz'), ('1066', 'runs1066.tar.xz')):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and b.startswith(('H3_', 'H1_')): ARC[(sec, b[:-4])] = tf.extractfile(m).read().decode().splitlines()
def one(lines, Li, k, mode):
    r = meas('x', lines, n, Li, k); h, c, st = load(lines); n_ = len(c['t']); k0 = int(0.8 * n_)
    P1 = c['Phi1'][k0:].mean(); ph = h['MS1'] * P1
    if mode == 'DIRK':
        kap = float([l for l in lines if l.startswith('# 1058 DIRK')][0].split()[5]); Ln = 1.5; sg = h['MS2']
        ph += kap * (math.pi / h['C'] ** 2) * (1 / Ln - 1 / (Ln + sg))
    dJ = ph / (2 * math.pi); r['Erule'] = r['D'] + r['mu'] / n ** 3 * dJ; r['dJf'] = dJ; r['h'] = h; return r
def ser(sec, fmt, Li, ks, mode):
    rs = [one(ARC[(sec, fmt.format(k=kt))], Li, kv, mode) for kt, kv in ks]; k = [r['k'] for r in rs]
    f0 = lambda key: np.polyfit(k, [r[key] for r in rs], 1)[1]
    return dict(Erule=f0('Erule'), E0=f0('Ek'), D0=f0('D'), dJf=f0('dJf'), J0=f0('Jt'), h=rs[0]['h'], mu=rs[0]['mu'])
K65 = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0))
def cl_p(h, L):
    MT = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / MT; c1 = (h['G1'] / 2 - 0.5) * h['M2'] / MT + (h['G1'] / 2) * h['M1'] / MT
    return mu ** 2 / (n ** 3 * L ** 2 * h['C'] ** 2) * h['MS1'] * c1 / h['M1']
out = {}
pr('=== H1068r (GLOWNA R): 1058 (DIRK, oba stany L 3/2): Delta_rule wobec Delta_E0 ===')
okr = True
for ch in ('F0', 'F1'):
    a = ser('1058', 'H3_P_F_H_' + ch + '_n2_L3_q10_{k}', 1.5, K65, 'DIRK'); b = ser('1058', 'H1_P_F_H_' + ch + '_n2_L3_q10_{k}', 1.5, K65, 'DIRK')
    dr, de, dd = a['Erule'] - b['Erule'], a['E0'] - b['E0'], a['D0'] - b['D0']; ok = abs(dr / de - 1) < 1e-3; okr &= ok
    pr(f"  {ch}: Delta_rule {MHZ(dr):.3f} MHz | Delta_E0 {MHZ(de):.3f} | Delta_D {MHZ(dd):.3f} | rule/E0 {dr / de:.6f} {'T' if ok else 'N'} | dJ_faz j3 {a['dJf']:+.3e} j1 {b['dJf']:+.3e} | J0-2 j3 {a['J0'] - 2:+.3e} j1 {b['J0'] - 2:+.3e}")
pr(f"H1068r: {'TAK' if okr else 'NIE'}")
pr('=== H1068s (GLOWNA S): 1065 q 10 (SPHI, L 2 / L 1): Delta_rule wobec 1,66412862e-6 + Delta_p ===')
oks = True; DR = {}
for ch in ('F0', 'F1'):
    a = ser('1065', 'H3_P_F_H_' + ch + '_n2_L4_q10_{k}', 2.0, K65, 'SPHI'); b = ser('1065', 'H1_P_F_H_' + ch + '_n2_L2_q10_{k}', 1.0, K65, 'SPHI')
    dp = cl_p(a['h'], 2.0) - cl_p(b['h'], 1.0); pred = PRED + dp; dr = a['Erule'] - b['Erule']; DR[ch] = dr; ok = abs(dr / pred - 1) < 2e-3; oks &= ok
    pr(f"  {ch}: Delta_rule {MHZ(dr):.3f} MHz | pred {MHZ(pred):.3f} (el. {MHZ(PRED):.3f} + proton {MHZ(dp):+.3f}) | rule/pred {dr / pred:.6f} {'T' if ok else 'N'} | Delta_D {MHZ(a['D0'] - b['D0']):.3f} | dJ_faz j3 {a['dJf']:+.3e} j1 {b['dJf']:+.3e}")
pr(f"H1068s: {'TAK' if oks else 'NIE'}")
pr('=== H1068q: 1066 q 10 / 30 / 100 ===')
okq = True
for ch in ('F0', 'F1'):
    v = []
    for q in (10, 30, 100):
        sec = '1065' if q == 10 else '1066'
        a = ser(sec, f'H3_P_F_H_{ch}_n2_L4_q{q}_' + '{k}', 2.0, K65, 'SPHI'); b = ser(sec, f'H1_P_F_H_{ch}_n2_L2_q{q}_' + '{k}', 1.0, K65, 'SPHI'); v.append(a['Erule'] - b['Erule'])
    sp = (max(v) - min(v)) / np.mean(v); ok = sp < 1e-3; okq &= ok
    pr(f"  {ch}: Delta_rule q10/30/100 " + ' / '.join(f'{MHZ(x):.3f}' for x in v) + f" MHz | rozrzut {sp:.2e} {'T' if ok else 'N'}")
pr(f"H1068q: {'TAK' if okq else 'NIE'}")
pr('=== H1068m (raport) ===')
m = MHZ((DR['F0'] + DR['F1']) / 2)
pr(f"  srednia F (1065 q 10) {m:.3f} MHz = {CM(m):.5f} cm = {MZ2E(m):.5f} ueV; wobec 2P3/2-2P1/2 {HAG} {(m - HAG) / HAG:+.3e}; wobec 2P3/2-2S1/2 {HAG2} (2S1/2 = 2P1/2 w SPHI) {(m - HAG2) / HAG2:+.3e}")
for ch in ('F0', 'F1'): v = MHZ(DR[ch]); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.5f} cm = {MZ2E(v):.5f} ueV, {(v - HAG) / HAG:+.3e}")
pr('=== WERDYKTY ===')
for k, v in (('r', okr), ('s', oks), ('q', okq)): pr(f"H1068{k}: {'TAK' if v else 'NIE'}")
