# Audit 1093: rules H1093h, d, z, l, j, f (prereg1093.txt).  Level reading as ana1087 (EJs, rule 1068); prediction out/pred1093.json (made before the runs).
# python3 ana1093.py  (3D3/2 runs in out/runs; env REF = directory with the extracted runs1092: 3D5/2 and the change).
import os, json, numpy as np
D93 = os.path.dirname(os.path.abspath(__file__)); P69 = os.path.join(D93, '..', 'section-1069', 'ana1069.py')
src = open(P69).read(); src = src[:src.index('S = {(j, ch)')]; __file__ = P69; exec(src)
D = D93; KT = (('k05', 0.5), ('k10', 1.0)); REF = os.environ['REF']; PJ = json.load(open(os.path.join(D, 'out', 'pred1093.json')))
def load(lines):
    h, c, st = _load(lines); c = dict(c); c['EJ'] = c['EJs']; return h, c, st
def allser(d):
    global O
    O = d; return {(j, ch): ser(j, ch) for j in (5, 3) for ch in ('F0', 'F1')}
S0 = allser(REF); O = os.path.join(D, 'out', 'runs'); S = {(j, ch): S0[(5, ch)] if j == 5 else ser(3, ch) for j in (5, 3) for ch in ('F0', 'F1')}; H = {}
pr('=== H1093h ==='); H['h'] = all(not g['bad'] and g['held'] for g in S.values())
for (j, ch), g in S.items(): pr(f"  {ch} j {j}/2: " + ('BAD' if g['bad'] else f"held {g['held']} | L0 - {g['Li']} {g['L0'] - g['Li']:+.3e} | J0 - 3 {g['J0'] - 3:+.3e} | ncyc " + '/'.join(str(r['ncyc']) for r in g['rs'])))
def dev(SS, ch):
    a, b = SS[(5, ch)], SS[(3, ch)]; pd = PRED + cl_p(a['h'], 3.0) - cl_p(b['h'], 2.0)
    v = [MHZ(x['Erule'] - y['Erule'] - pd) for x, y in zip(a['rs'], b['rs'])]; return v + [2 * v[0] - v[1]], MHZ(pd)
pp = [PJ['k05']['tot'], PJ['k10']['tot'], PJ['k0']]; V = {}
pr('=== H1093d (GLOWNA D): odchylka rozszczepienia od Diraca + protonu [MHz]: k 0,5 / k 1 / k -> 0 ==='); H['d'] = H['h']
if H['h']:
    for ch in ('F0', 'F1'):
        o, pd = dev(S, ch); r, _ = dev(S0, ch); V[ch] = o[2] + pd; ok = all(abs(o[i] - pp[i]) <= .10 for i in (0, 1)) and abs(o[2] - pp[2]) <= .15; H['d'] &= ok
        f = lambda v: ' / '.join(f'{x:+.3f}' for x in v)
        pr(f"  {ch}: bieg {f(o)} | prognoza {f(pp)} | roznica {f([x - y for x, y in zip(o, pp)])} {'T' if ok else 'N'} | 1092 {f(r)} | zmiana {f([x - y for x, y in zip(o, r)])}")
        pr(f"      rozszczepienie k -> 0: {V[ch]:.3f} MHz = {CM(V[ch]):.4f} cm = {MZ2E(V[ch]):.5f} ueV (Dirac + proton {pd:.3f})")
    m = (V['F0'] + V['F1']) / 2; pr(f"  srednia F {m:.3f} MHz = {CM(m):.4f} cm = {MZ2E(m):.5f} ueV | / Dirac {m / MHZ(PRED):.6f}")
H['z'] = H['h'] and all(abs(V[c] - dev(S, c)[1]) <= .30 for c in V); pr(f"=== H1093z: |odchylka k -> 0| <= 0,30 MHz w F0 i F1: {'T' if H['z'] else 'N'} ===")
pr('=== H1093l (L 3D3/2), H1093j (J), H1093f (falowanie) ==='); H['l'] = H['j'] = H['f'] = H['h']
for j in (3,):
    for ch in ('F0', 'F1'):
        for (kt, kv) in KT:
            h, c, st = load(rd(f'{ST[j][0]}_P_F_H_{ch}_{ST[j][1]}_q10_{kt}')); n_ = len(c['t']); k0 = int(.8 * n_); Lo = c['L'][k0:].mean() - ST[j][2]; Jo = c['J_tot'][k0:].mean() - 3
            Lp, Jp = (PJ[kt]['L'], PJ[kt]['J']) if j == 3 else (PJ['yc'], PJ['yc']); gj = abs(Jo - Jp) <= 5e-6; H['j'] &= gj; s = f"  {ch} j {j}/2 {kt}: L {Lo:+.3e} / {Lp:+.3e} | J {Jo:+.4e} / {Jp:+.4e} {'T' if gj else 'N'}"
            if j == 3: gl = abs(Lo - Lp) <= 3e-5; w = np.ptp(c['L'][n_ // 2:]); gf = w <= 3e-6; H['l'] &= gl; H['f'] &= gf; s += f" | L {'T' if gl else 'N'} | p-p L {w:.1e} / {PJ[kt]['pp']:.1e} {'T' if gf else 'N'} | kat {c['dtheta-2pi'].sum():.4f} / {PJ[kt]['om']:.4f}"
            pr(s)
pr('=== WERDYKTY ===')
for k in 'hdzljf': pr(f"H1093{k}: {'TAK' if H[k] else 'NIE'}")
