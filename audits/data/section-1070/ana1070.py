# Audit 1070: rules H1070h, d, l, c (pre-registered in prereg1070.txt).  Functions of ../section-1069/ana1069.py (meas ana911, rule 1068, n 3, SPHI);
# k 0.5 / 1 / 2 from ../section-1069/runs/runs1069.tar.xz, k 0.125 / 0.25 from out/runs.
import os, math, tarfile, numpy as np
D1070 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1070, '..', 'section-1069', 'ana1069.py')).read(); src = src[:src.index('S = {(j, ch)')]
__file__ = os.path.join(D1070, '..', 'section-1069', 'ana1069.py'); exec(src); D = D1070
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-1069', 'runs', 'runs1069.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt'): ARC[b[:-4]] = tf.extractfile(m).read().decode().splitlines()
def rd(name):
    p = os.path.join(D, 'out', 'runs', name + '.txt'); return open(p).read().splitlines() if os.path.exists(p) else ARC[name]
KV = {'k0125': 0.125, 'k025': 0.25, 'k05': 0.5, 'k10': 1.0, 'k20': 2.0}
def run(j, ch, kt):
    ar, tg, Li = ST[j]; r = one(rd(f'{ar}_P_F_H_{ch}_{tg}_q10_{kt}'), Li, KV[kt])
    if 'Ek' in r: r['R'] = r['D'] - r['Rr']
    return r
fit = lambda rs, key, deg=1: np.polyfit([r['k'] for r in rs], [r[key] for r in rs], deg)[deg]
NEW = [(3, 'k0125'), (3, 'k025'), (5, 'k025')]
pr('=== H1070h (GLOWNA H): nowe biegi ===')
okh = True; RUN = {}
for ch in ('F0', 'F1'):
    for j in (5, 3):
        for kt in (('k0125', 'k025', 'k05', 'k10', 'k20') if j == 3 else ('k025', 'k05', 'k10', 'k20')): RUN[(j, ch, kt)] = run(j, ch, kt)
    for j, kt in NEW:
        r = RUN[(j, ch, kt)]; ok = 'Ek' in r and not r['st'] and abs(r['Lk'] / r['Li'] - 1) <= 1e-2 and abs(r['dr']) < 1e-6; okh &= ok
        pr(f"  {ch} j {j}/2 {kt}: Lk {r.get('Lk', float('nan')):.6f} dL {r.get('dL', float('nan')):+.2e} dr {r.get('dr', float('nan')):+.2e} ncyc {r['ncyc']} Jr {r.get('Jr', float('nan')):.6f} st {r['st']} {'T' if ok else 'N'}")
    if all('Ek' in RUN[(3, ch, kt)] for kt in ('k0125', 'k025')):
        dl = fit([RUN[(3, ch, kt)] for kt in ('k0125', 'k025', 'k05')], 'dL'); ok = abs(dl) <= 3e-4; okh &= ok; pr(f"  {ch} eliptyczna dL0 (k 0,125 / 0,25 / 0,5) {dl:+.2e} {'T' if ok else 'N'}")
pr(f"H1070h: {'TAK' if okh else 'NIE'}")
pr('=== per k: D - R_ref [MHz] ===')
for ch in ('F0', 'F1'):
    for j in (5, 3): pr(f"  {ch} j {j}/2: " + ' | '.join(f"k {r['k']}: {MHZ(r['R']):+.3f}" for kt, r in sorted(((kt, RUN[(j, ch, kt)]) for (jj, c, kt) in RUN if jj == j and c == ch), key=lambda x: KV[x[0]]) if 'R' in r))
pr('=== H1070d (GLOWNA D): Delta_rule (kolowa k 0,5/1/2; eliptyczna k 0,125/0,25/0,5) / prognoza ===')
okd = True; DR = {}
for ch in ('F0', 'F1'):
    c = [RUN[(5, ch, kt)] for kt in ('k05', 'k10', 'k20')]; e = [RUN[(3, ch, kt)] for kt in ('k0125', 'k025', 'k05')]
    if any('Ek' not in r for r in c + e): okd = False; pr(f"  {ch}: brak"); continue
    dp = cl_p(c[0]['h'], 3.0) - cl_p(e[0]['h'], 2.0); pred = PRED + dp; dr = fit(c, 'Erule') - fit(e, 'Erule'); DR[ch] = dr
    ok = abs(dr / pred - 1) <= 2e-3; okd &= ok
    pr(f"  {ch}: Delta_rule {MHZ(dr):.3f} MHz | pred {MHZ(pred):.3f} | rule/pred {dr / pred:.6f} {'T' if ok else 'N'}")
pr(f"H1070d: {'TAK' if okd else 'NIE'}")
pr('=== H1070l: kolowa k 0,25 wobec prostej 1069 ===')
okl = True
for ch in ('F0', 'F1'):
    c = [RUN[(5, ch, kt)] for kt in ('k05', 'k10', 'k20')]; r = RUN[(5, ch, 'k025')]
    if 'R' not in r: okl = False; continue
    p = np.polyfit([x['k'] for x in c], [x['R'] for x in c], 1); dv = r['R'] - np.polyval(p, 0.25); ok = abs(MHZ(dv)) <= 0.5; okl &= ok
    pr(f"  {ch}: odchylenie {MHZ(dv):+.3f} MHz {'T' if ok else 'N'}")
pr(f"H1070l: {'TAK' if okl else 'NIE'}")
pr('=== H1070c: reszta eliptycznej k 0 (k 0,125/0,25/0,5) wobec 1069 liniowej ===')
okc = True
for ch in ('F0', 'F1'):
    e = [RUN[(3, ch, kt)] for kt in ('k0125', 'k025', 'k05')]; o = [RUN[(3, ch, kt)] for kt in ('k05', 'k10', 'k20')]
    if any('R' not in r for r in e): okc = False; continue
    a, b = MHZ(fit(e, 'R')), MHZ(fit(o, 'R')); ok = abs(a - b) > 3; okc &= ok
    pr(f"  {ch}: nowa {a:+.3f} MHz | 1069 {b:+.3f} | roznica {a - b:+.3f} {'T (krzywizna)' if ok else 'N'}")
pr(f"H1070c: {'TAK' if okc else 'NIE'}")
pr('=== RAPORT ===')
for ch in ('F0', 'F1'):
    e5 = [RUN[(3, ch, kt)] for kt in ('k0125', 'k025', 'k05', 'k10', 'k20')]; c = [RUN[(5, ch, kt)] for kt in ('k05', 'k10', 'k20')]
    if any('Ek' not in r for r in e5): continue
    Ec = fit(c, 'Erule')
    v = dict(lin3=fit(e5[:3], 'Erule'), lin2=2 * e5[0]['Erule'] - e5[1]['Erule'], par5=fit(e5, 'Erule', 2), par3=fit(e5[:3], 'Erule', 2))
    pr(f"  {ch}: Delta wg wariantu eliptycznej: " + ' | '.join(f"{k} {MHZ(Ec - x):.3f} ({(Ec - x) / (PRED + cl_p(c[0]['h'], 3.0) - cl_p(e5[0]['h'], 2.0)):.5f})" for k, x in v.items()))
if len(DR) == 2:
    m = MHZ((DR['F0'] + DR['F1']) / 2); pr(f"  srednia F {m:.3f} MHz = {CM(m):.4f} cm = {MZ2E(m):.5f} ueV | / Dirac {(DR['F0'] + DR['F1']) / 2 / PRED:.6f}")
    for ch in ('F0', 'F1'): v = MHZ(DR[ch]); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.4f} cm = {MZ2E(v):.5f} ueV")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('d', okd), ('l', okl), ('c', okc)): pr(f"H1070{k}: {'TAK' if v else 'NIE'}")
