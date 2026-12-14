# Audit 1071: rules H1071h, t, d, m (pre-registered in prereg1071.txt).  Functions of ../section-1069/ana1069.py (meas ana911, rule 1068, n 3, SPHI).
# Elliptic k 0.125 from out/runs (*_T4), k 0.25 from runs1070, k 0.5 / 1 / 2 and circular from runs1069.
import os, math, tarfile, numpy as np
D1071 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1071, '..', 'section-1069', 'ana1069.py')).read(); src = src[:src.index('S = {(j, ch)')]
__file__ = os.path.join(D1071, '..', 'section-1069', 'ana1069.py'); exec(src); D = D1071
ARC = {}
for sec in ('1069', '1070'):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz'), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt'): ARC[b[:-4]] = tf.extractfile(m).read().decode().splitlines()
def rd(name):
    p = os.path.join(D, 'out', 'runs', name + '.txt'); return open(p).read().splitlines() if os.path.exists(p) else ARC[name]
KV = {'k0125': 0.125, 'k025': 0.25, 'k05': 0.5, 'k10': 1.0, 'k20': 2.0}
def run(j, ch, kt, sfx=''):
    ar, tg, Li = ST[j]; r = one(rd(f'{ar}_P_F_H_{ch}_{tg}_q10_{kt}{sfx}'), Li, KV[kt])
    if 'Ek' in r: r['R'] = r['D'] - r['Rr']
    return r
fit = lambda rs, key, deg=1: np.polyfit([r['k'] for r in rs], [r[key] for r in rs], deg)[deg]
okh = True; E = {}; C = {}
pr('=== H1071h (GLOWNA H) ===')
for ch in ('F0', 'F1'):
    E[ch] = [run(3, ch, 'k0125', '_T4'), run(3, ch, 'k025'), run(3, ch, 'k05'), run(3, ch, 'k10'), run(3, ch, 'k20')]; C[ch] = [run(5, ch, kt) for kt in ('k05', 'k10', 'k20')]
    r = E[ch][0]; ok = 'Ek' in r and not r['st'] and abs(r['Lk'] / r['Li'] - 1) <= 1e-2 and abs(r['dr']) < 1e-6; okh &= ok
    pr(f"  {ch} k 0,125 T4: Lk {r.get('Lk', float('nan')):.6f} dL {r.get('dL', float('nan')):+.2e} dr {r.get('dr', float('nan')):+.2e} ncyc {r['ncyc']} Jr {r.get('Jr', float('nan')):.6f} st {r['st']} {'T' if ok else 'N'}")
    if ok: dl = fit(E[ch][:3], 'dL'); o2 = abs(dl) <= 3e-4; okh &= o2; pr(f"  {ch} dL0 (k 0,125 / 0,25 / 0,5) {dl:+.2e} {'T' if o2 else 'N'}")
pr(f"H1071h: {'TAK' if okh else 'NIE'}")
pr('=== H1071t: k 0,25 F=0, TEND 1,44e6 wobec 3,6e5 ===')
t4 = run(3, 'F0', 'k025', '_T4'); t1 = E['F0'][1]; okt = 'R' in t4 and abs(MHZ(t4['R'] - t1['R'])) <= 1.0
pr(f"  D - R_ref T4 {MHZ(t4['R']):+.3f} | 1070 {MHZ(t1['R']):+.3f} | roznica {MHZ(t4['R'] - t1['R']):+.3f} MHz | dr T4 {t4['dr']:+.2e} | E_rule roznica {MHZ(t4['Erule'] - t1['Erule']):+.3f} MHz")
pr(f"H1071t: {'TAK' if okt else 'NIE'}")
pr('=== H1071d (GLOWNA D): kolowa liniowo k 0,5/1/2; eliptyczna parabola k 0,125/0,25/0,5 ===')
okd = True; DR = {}
for ch in ('F0', 'F1'):
    if any('Ek' not in r for r in E[ch][:3]): okd = False; continue
    pred = PRED + cl_p(C[ch][0]['h'], 3.0) - cl_p(E[ch][0]['h'], 2.0); Ec = fit(C[ch], 'Erule'); dr = Ec - fit(E[ch][:3], 'Erule', 2); DR[ch] = dr
    ok = abs(dr / pred - 1) <= 2e-3; okd &= ok
    pr(f"  {ch}: Delta_rule {MHZ(dr):.3f} MHz | pred {MHZ(pred):.3f} | rule/pred {dr / pred:.6f} {'T' if ok else 'N'}")
    v = dict(lin3=fit(E[ch][:3], 'Erule'), para=2 * E[ch][0]['Erule'] - E[ch][1]['Erule'], par5=fit(E[ch], 'Erule', 2))
    pr(f"     warianty: " + ' | '.join(f"{k} {MHZ(Ec - x):.3f} ({(Ec - x) / pred:.5f})" for k, x in v.items()))
pr(f"H1071d: {'TAK' if okd else 'NIE'}")
pr('=== H1071m: wyraz wolny D - R_ref z pary k 0,125-0,25 ===')
okm = True
for ch, lim in (('F0', 7.18), ('F1', 7.34)):
    a = MHZ(2 * E[ch][0]['R'] - E[ch][1]['R']); ok = a < lim; okm &= ok
    pr(f"  {ch}: {a:+.3f} MHz (prog {lim}) {'T' if ok else 'N'} | per k D - R_ref " + ' / '.join(f"{MHZ(r['R']):+.3f}" for r in E[ch]) + f" | parabola k0 {MHZ(fit(E[ch][:3], 'R', 2)):+.3f} | kolowa k0 {MHZ(fit(C[ch], 'R')):+.3f}")
pr(f"H1071m: {'TAK' if okm else 'NIE'}")
pr('=== RAPORT ===')
if len(DR) == 2:
    m = MHZ((DR['F0'] + DR['F1']) / 2)
    pr(f"  srednia F {m:.3f} MHz = {CM(m):.4f} cm = {MZ2E(m):.5f} ueV | / Dirac {(DR['F0'] + DR['F1']) / 2 / PRED:.6f} | Dirac x (1 + 2 a_e) {(m / (MHZ(PRED) * (1 + 2 * AE)) - 1):+.3e} | silnik {(m / ENG - 1):+.3e}")
for ch in DR: v = MHZ(DR[ch]); pr(f"  {ch}: {v:.3f} MHz = {CM(v):.4f} cm = {MZ2E(v):.5f} ueV")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('t', okt), ('d', okd), ('m', okm)): pr(f"H1071{k}: {'TAK' if v else 'NIE'}")
