# Audit 1096: rules H1096h, l, d, g, p (prereg1096.txt).  Level: EJs, rule 1068; the anomalous phase (AEPSI 2) acts through J, so it is added as (mu / n^3) x phase.
import os, sys, json, math, numpy as np
D96 = os.path.dirname(os.path.abspath(__file__)); P94 = os.path.join(D96, '..', 'section-1094', 'ana1094.py')
src = open(P94).read(); src = src[:src.index("RR = {(a, ch, k)")]; __file__ = P94; exec(src)
R_ = os.environ.get('RUNS', os.path.join(D96, 'out', 'runs')); PJ = json.load(open(os.path.join(D96, 'out', 'pred1096b.json'))); a_e = 2.00231930436 / 2 - 1; mu_ = 1836.15267343 / 1837.15267343
AE_ = lambda L, s: MHZ(s * a_e * mu_ / (8 * 137.0 ** 2 * L * (L - s))); EA, ED = AE_(1., -.5), AE_(2., .5); DA = MHZ(PRED) + ED - EA; dJa = {'A': EA, 'D': ED}; H = {}
RR = {}
for ch in ('F0', 'F1'):
    for g in ('G5', 'G10'):
        for a, L in (('A', 2), ('D', 4)):
            for k in ('k05', 'k10'):
                if g == 'G10' and a == 'D' and k == 'k10': continue
                RR[(g, a, ch, k)] = one(f'{g}_{a}_P_F_H_{ch}_n2_L{L}_q10_{k}', L / 2)
H['h'] = all(r['ok'] for r in RR.values()); H['l'] = H['d'] = H['h']
pr('=== H1096h, H1096l: punkt blokady (bieg / prognoza; J bez fazy protonu i a_e) ===')
for (g, a, ch, k), r in sorted(RR.items()):
    gv = {'G5': '0.0005', 'G10': '0.001'}[g]; q = PJ[f'2_{gv}_{0.5 if k == "k05" else 1.0}']; Li = 1 if a == 'A' else 2; Lp, Jp = (q['L'], q['J']) if a == 'A' else (q['yc'], q['yc'])
    fz = (r['Er'] - r['D']) * 8 / mu_ + dJa[a] / MHZ(1) * 8 / mu_; Lo, Jo = r['Lk'] - Li, r['Jt'] - 2 - fz; ok = abs(Lo - Lp) <= 3e-6 and abs(Jo - Jp) <= 1e-6; H['l'] &= ok
    pr(f"  {g} {'2P1/2' if a == 'A' else '2P3/2'} {ch} {k}: L {Lo:+.4e} / {Lp:+.4e} | J {Jo:+.4e} / {Jp:+.4e} {'T' if ok else 'N'} | {'ust.' if r['ok'] else 'NIEUSTALONY'}")
pr(f'=== H1096d (GLOWNA D): odchylka 2P3/2 - 2P1/2 od Diraca + a_e + protonu [MHz] (bieg / prognoza); Dirac + a_e {DA:.3f} ==='); V = {}
for ch in ('F0', 'F1'):
    for g, gv in (('G5', '0.0005'), ('G10', '0.001')):
        v = {}
        for k in ('k05', 'k10'):
            x, y = RR[(g, 'D', ch, k if g == 'G5' else 'k05')], RR[(g, 'A', ch, k)]; pd = MHZ(PRED + cl_p(x['h'], 2.0) - cl_p(y['h'], 1.0)); v[k] = MHZ(x['Er'] - y['Er']) - pd
        v['k0'] = 2 * v['k05'] - v['k10']; V[(g, ch)] = v['k0']
        for k, kk, tol in (('k05', '0.5', .1), ('k10', '1.0', .1), ('k0', 'k0', .2)):
            p = PJ[f'2_{gv}_{kk}']; p = p if k == 'k0' else p['tot']; ok = abs(v[k] - p) <= tol; H['d'] &= ok; pr(f"  {ch} {g} {k}: {v[k]:+.3f} / {p:+.3f} | roznica {v[k] - p:+.3f} (prog {tol}) {'T' if ok else 'N'}")
pg = 2 * PJ['2_0.0005_k0'] - PJ['2_0.001_k0']; H['g'] = H['h']; G0 = []
for ch in ('F0', 'F1'): z = 2 * V[('G5', ch)] - V[('G10', ch)]; G0.append(z); ok = abs(z) <= .5; H['g'] &= ok; pr(f"  {ch}: k -> 0, GAM -> 0 liniowo: {z:+.3f} (prognoza {pg:+.3f}) {'T' if ok else 'N'}")
for nm, d in (('GAM 5e-4, k -> 0', [V[('G5', 'F0')], V[('G5', 'F1')]]), ('GAM -> 0, k -> 0', G0)):
    e = []
    for ch, z in zip(('F0', 'F1'), d): pd = MHZ(cl_p(RR[('G5', 'D', ch, 'k05')]['h'], 2.0) - cl_p(RR[('G5', 'A', ch, 'k05')]['h'], 1.0)); t = DA + pd + z; e.append(t); pr(f"  {nm} {ch}: {t:.3f} MHz = {CM(t):.5f} cm = {MZ2E(t):.5f} ueV")
    m = np.mean(e); V[nm] = m; pr(f"  {nm} srednia F: {m:.3f} MHz = {CM(m):.5f} cm = {MZ2E(m):.5f} ueV | wobec pomiaru 10 969,045(15) MHz (Hagley, Pipkin 1994): {m - 10969.045:+.3f} MHz ({m / 10969.045 - 1:+.2e})")
H['p'] = H['h'] and abs(V['GAM 5e-4, k -> 0'] - 10969.045) <= 1.0
pr('=== WERDYKTY ===')
for k in 'hldgp': pr(f"H1096{k}: {'TAK' if H[k] else 'NIE'}")
