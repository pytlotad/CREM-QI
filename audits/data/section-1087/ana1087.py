# Audit 1087: rules H1087i, h, d, j (pre-registered in prereg1087.txt).  = ana1081.py with EJ := EJs (local1085 CMD 1).  ana1069.py method (meas from ana911, linear k -> 0, rule 1068, n 3)
# with EJ := EJa (cycle time mean of E_J, local1080 EAVG 1) instead of Eev; the same runs also read with Eev (must reproduce 1069).
import os, math, tarfile, numpy as np
D1087 = os.path.dirname(os.path.abspath(__file__)); P69 = os.path.join(D1087, '..', 'section-1069', 'ana1069.py')
src = open(P69).read(); src = src[:src.index('S = {(j, ch)')]; __file__ = P69; exec(src)
D = D1087; O = os.path.join(D, 'out', 'runs'); COL = ['EJs']
def load(lines):
    h, c, st = _load(lines); c = dict(c); c['EJ'] = c[COL[0]]; return h, c, st
def tarlines(name):
    with tarfile.open(os.path.join(D, '..', 'section-1069', 'runs', 'runs1069.tar.xz')) as t: return t.extractfile(f'runs/{name}.txt').read().decode().splitlines()
def same(new, old):
    a = [l for l in new if not l.startswith('# 1080') and not l.startswith('# 1085') and not l.startswith('# k t')]; a = [l if l.startswith('#') else ' '.join(l.split(' ')[:-7]) for l in a]
    return a == [l for l in old if not l.startswith('# k t')]
pr('=== H1087i: identycznosc z runs1069 (poza EJa) ===')
oki = True
for j in (5, 3):
    for ch in ('F0', 'F1'):
        for kt, kv in KT:
            nm = f'{ST[j][0]}_P_F_H_{ch}_{ST[j][1]}_q10_{kt}'; ok = same(rd(nm), tarlines(nm)); oki &= ok; pr(f"  {nm}: {'T' if ok else 'N'}")
pr(f"H1087i: {'TAK' if oki else 'NIE'}")
def run(col):
    COL[0] = col; return {(j, ch): ser(j, ch) for j in (5, 3) for ch in ('F0', 'F1')}
SE = run('Eev'); SA = run('EJa'); S = run('EJs')
pr('=== H1087h (GLOWNA H) = H1069h ===')
okh = True
for (j, ch), g in S.items():
    if g['bad']: okh = False; pr(f"  {ch} j {j}/2: BAD"); continue
    okh &= g['held']; pr(f"  {ch} j {j}/2: L0 - {g['Li']} {g['L0'] - g['Li']:+.3e} | dL0 {g['dL0']:+.2e} | J0 - 3 {g['J0'] - 3:+.3e} | dJ_faz {g['dJf']:+.3e} | held {'T' if g['held'] else 'N'}"
                     + ' | ncyc ' + '/'.join(str(r['ncyc']) for r in g['rs']) + ' | st ' + '/'.join(str(r['st']) for r in g['rs']))
pr(f"H1087h: {'TAK' if okh else 'NIE'}")
def delta(SS):
    out = {}
    for ch in ('F0', 'F1'):
        a, b = SS[(5, ch)], SS[(3, ch)]
        if a['bad'] or b['bad']: continue
        dp = cl_p(a['h'], 3.0) - cl_p(b['h'], 2.0); k = [r['k'] for r in a['rs']]; pk = [x['Erule'] - y['Erule'] for x, y in zip(a['rs'], b['rs'])]
        out[ch] = dict(dr=a['Erule'] - b['Erule'], pred=PRED + dp, dp=dp, pk=pk, q=np.polyfit(k, pk, 2)[2], dE0=a['E0'] - b['E0'], dD0=a['D0'] - b['D0'])
    return out
DA, DE, DAa = delta(S), delta(SE), delta(SA)
pr('=== H1087d (GLOWNA D): Delta_rule (EJs) / (Dirac + proton) w [0,998; 1,002] ===')
okd = len(DA) == 2
for ch, x in DA.items():
    ok = abs(x['dr'] / x['pred'] - 1) <= 2e-3; okd &= ok
    pr(f"  {ch}: Delta_rule {MHZ(x['dr']):.3f} MHz | pred {MHZ(x['pred']):.3f} (el. {MHZ(PRED):.3f} + proton {MHZ(x['dp']):+.3f}) | rule/pred {x['dr'] / x['pred']:.6f} {'T' if ok else 'N'}"
       + ' | per k ' + ' / '.join(f'{MHZ(v):.2f}' for v in x['pk']) + f" | kwadr. {MHZ(x['q']):.3f} | (EJa: {MHZ(DAa[ch]['dr']):.3f}, Eev: {MHZ(DE[ch]['dr']):.3f})")
pr(f"H1087d: {'TAK' if okd else 'NIE'}")
pr('=== H1087j: srednia F / Dirac w [0,999; 1,001] ===')
okj = len(DA) == 2
if okj:
    m = (DA['F0']['dr'] + DA['F1']['dr']) / 2; mm = MHZ(m); okj = abs(m / PRED - 1) <= 1e-3; me = MHZ((DE['F0']['dr'] + DE['F1']['dr']) / 2)
    pr(f"  srednia {mm:.3f} MHz = {CM(mm):.4f} cm = {MZ2E(mm):.5f} ueV | / Dirac {m / PRED:.6f} {'T' if okj else 'N'} | (Eev {me:.3f} MHz, / Dirac {me / MHZ(PRED):.6f})")
    pr(f"  roznica F1 - F0 {MHZ(DA['F1']['dr'] - DA['F0']['dr']):.3f} MHz (proton pred {MHZ(DA['F1']['dp'] - DA['F0']['dp']):.3f})")
pr(f"H1087j: {'TAK' if okj else 'NIE'}")
pr('=== RAPORT: reszta D - R_ref(J, L) per stan (k -> 0 liniowo; per k) ===')
for col, SS in (('EJs', S), ('EJa', SA), ('Eev', SE)):
    for (j, ch), g in SS.items():
        if g['bad']: continue
        rr = [r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) for r in g['rs']]; k = [r['k'] for r in g['rs']]
        pr(f"  {col} {ch} j {j}/2: per k " + ' / '.join(f'{MHZ(v):+.2f}' for v in rr) + f" | k0 lin. {MHZ(np.polyfit(k, rr, 1)[1]):+.3f} | kwadr. {MHZ(np.polyfit(k, rr, 2)[2]):+.3f} MHz")
for ch, x in DA.items(): pr(f"  {ch}: Delta_E0 {MHZ(x['dE0']):.3f} | Delta_D {MHZ(x['dD0']):.3f} MHz ({x['dD0'] / x['pred']:.6f})")
if len(DA) == 2:
    pr(f"  Dirac (mu) {MHZ(PRED):.3f} MHz; Dirac x (1 + 2 a_e) {MHZ(PRED) * (1 + 2 * AE):.3f}; silnik {ENG}; pomiaru 3D5/2 - 3D3/2 brak")
    for ch in ('F0', 'F1'): v = MHZ(DA[ch]['dr']); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.4f} cm = {MZ2E(v):.5f} ueV")
pr('=== WERDYKTY ===')
for k, v in (('i', oki), ('h', okh), ('d', okd), ('j', okj)): pr(f"H1087{k}: {'TAK' if v else 'NIE'}")
