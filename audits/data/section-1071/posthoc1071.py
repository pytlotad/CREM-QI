# Audit 1071 POST HOC (after out/ana1071.txt): level D - R_ref in consecutive windows of 10 % of the cycles (time drift of the level),
# elliptic k 0.25 (TEND 3.6e5 from 1070 and 1.44e6), k 0.125 (1.44e6, up to STOP), k 0.5 (1069), circular k 0.5 (1069); F=0.
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, 'ana1071.py')).read(); src = src[:src.index('okh = True')]
__file__ = os.path.join(D, 'ana1071.py'); exec(src)
def win(name, Li):
    h, c, st = load(rd(name)); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; n_ = len(c['t']); out = []
    ok = np.isfinite(c['EJ']) & np.isfinite(c['J_tot']); last = int(np.where(ok)[0][-1]) + 1 if ok.any() else 0
    for i in range(10):
        a, b = i * last // 10, (i + 1) * last // 10; J = c['J_tot'][a:b].mean(); E = c['EJ'][a:b].mean()
        out.append((c['t'][b - 1], MHZ(E + mu / (2 * J * J) - Rref(mu, M, h['C'], J, Li)), J - 3, c['L'][a:b].mean() - Li))
    return out, st
for nm, Li in (('H3_P_F_H_F0_n3_L4_q10_k025', 2.0), ('H3_P_F_H_F0_n3_L4_q10_k025_T4', 2.0), ('H3_P_F_H_F0_n3_L4_q10_k0125_T4', 2.0),
               ('H3_P_F_H_F0_n3_L4_q10_k05', 2.0), ('H5_P_F_H_F0_n3_L6_q10_k05', 3.0)):
    w, st = win(nm, Li); pr(f"{nm} ({st}):")
    pr('   t_end:      ' + ' '.join(f'{x[0]:9.0f}' for x in w)); pr('   D-Rref MHz: ' + ' '.join(f'{x[1]:+9.2f}' for x in w))
    pr('   J-3:        ' + ' '.join(f'{x[2]:+9.2e}' for x in w)); pr('   L-Li:       ' + ' '.join(f'{x[3]:+9.2e}' for x in w))
# Level from the settled part (windows 4..10 of 10, i.e. 30-100 % of valid cycles): mean of E_rule - and of D - R_ref - over windows,
# error = std of window means / sqrt(7); elliptic k -> 0 by weighted line / parabola over k 0.125 (T4) / 0.25 (T4) / 0.5 / 1 / 2; F=0, F=1.
def lev(name, Li):
    L = rd(name); h, c, st = load(L); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M
    ok = np.isfinite(c['EJ']) & np.isfinite(c['J_tot']); last = int(np.where(ok)[0][-1]) + 1; P = h['MS1'] * c['Phi1'] / (2 * math.pi)
    w = []
    for i in range(3, 10):
        a, b = i * last // 10, (i + 1) * last // 10; J = c['J_tot'][a:b].mean(); E = c['EJ'][a:b].mean(); Dd = E + mu / (2 * J * J)
        w.append((Dd + mu / n ** 3 * P[a:b].mean(), Dd - Rref(mu, M, h['C'], J, Li)))
    w = np.array(w); return w.mean(0), w.std(0, ddof=1) / math.sqrt(len(w)), h
pr('=== poziom z czesci ustalonej (okna 30-100 %), blad z rozrzutu okien ===')
for ch in ('F0', 'F1'):
    ks = [(0.125, f'H3_P_F_H_{ch}_n3_L4_q10_k0125_T4'), (0.25, f'H3_P_F_H_{ch}_n3_L4_q10_k025' + ('_T4' if ch == 'F0' else '')), (0.5, f'H3_P_F_H_{ch}_n3_L4_q10_k05'),
          (1.0, f'H3_P_F_H_{ch}_n3_L4_q10_k10'), (2.0, f'H3_P_F_H_{ch}_n3_L4_q10_k20')]
    el = [(k,) + lev(nm, 2.0) for k, nm in ks]; ci = [(k,) + lev(f'H5_P_F_H_{ch}_n3_L6_q10_{t}', 3.0) for k, t in ((0.5, 'k05'), (1.0, 'k10'), (2.0, 'k20'))]
    pr(f"{ch} eliptyczna D - R_ref [MHz]: " + ' | '.join(f"k {k}: {MHZ(m[1]):+.2f} +- {MHZ(e[1]):.2f}" for k, m, e, _ in el))
    pr(f"{ch} kolowa    D - R_ref [MHz]: " + ' | '.join(f"k {k}: {MHZ(m[1]):+.3f} +- {MHZ(e[1]):.3f}" for k, m, e, _ in ci))
    pred = PRED + cl_p(ci[0][3], 3.0) - cl_p(el[0][3], 2.0)
    Ec = np.polyfit([x[0] for x in ci], [x[1][0] for x in ci], 1)[1]
    for lab, sel, deg in (('liniowo k 0,125/0,25/0,5', el[:3], 1), ('parabola k 0,125/0,25/0,5', el[:3], 2), ('liniowo 5 pkt', el, 1), ('parabola 5 pkt', el, 2)):
        k = np.array([x[0] for x in sel]); y = np.array([x[1][0] for x in sel]); s = np.array([x[2][0] for x in sel])
        p, cv = np.polyfit(k, y, deg, w=1 / s, cov='unscaled'); E0 = p[deg]; sE = math.sqrt(cv[deg, deg])
        pr(f"   Delta_rule ({lab}) {MHZ(Ec - E0):.2f} +- {MHZ(sE):.2f} MHz / pred {(Ec - E0) / pred:.5f} +- {sE / pred:.5f}")
