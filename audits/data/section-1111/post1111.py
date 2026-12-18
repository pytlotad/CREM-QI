# Audit 1111 POST HOC: is the drift of the 2P1/2 level the centre-of-mass motion?  python3 -B post1111.py [env RUNS]
# D_raw = EJs + mu/(2J^2) + phase term (no c.m. correction); cm = correction of 1097; P2 = |P|^2/(2 MT).  Means in 10 equal parts and fits D = a + b * q.
import os, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); p = os.path.join(D0, 'ana1111.py'); s = open(p).read(); __file__ = p; exec(s[:s.index('R = {f')]); pr = lambda t: print(t, flush=True)
for k in ('N_F0', 'N_F1', 'K_F0', 'K_F1', 'P_F0'):
    r = rd(k, 2. if k[0] == 'P' else 1.); r['Draw'] = r['D'] + r['cm']; t = r['t']; T = t[-1]; m = lambda q, i: r[q][(t >= i * T / 10) & (t < (i + 1) * T / 10)].mean()
    pr(f'{k}: dziesiate czesci (MHz, wzgledem pierwszej): D_poprawione | D_surowe | poprawka cm | P2/2M | x 1e-6')
    for i in range(10): pr(f"   {i * T / 10:8.0f} {m('D', i) - m('D', 0):+9.4f} {m('Draw', i) - m('Draw', 0):+9.4f} {m('cm', i) - m('cm', 0):+9.4f} {m('P2', i) - m('P2', 0):+9.4f} {1e6 * m('x', i):+7.2f}")
    if k[0] != 'P':
        u = t >= 1e5; A = np.polyfit(r['P2'][u], r['Draw'][u], 1); B = np.polyfit(r['P2'][u], r['D'][u], 1)
        pr(f'   dopasowanie t >= 100 tys.: D_surowe = a + ({A[0]:+.3f}) P2/2M, D_poprawione = a + ({B[0]:+.3f}) P2/2M; reszta std {np.std(r["Draw"][u] - np.polyval(A, r["P2"][u])):.3f} MHz')
        pr(f'   D_surowe - P2/2M (atom calkowicie odjety jako ruch swobodny), polowki 300-650 / 650-1000: {av(r, "Draw", 3e5, 65e4) - av(r, "P2", 3e5, 65e4):+.4f} {av(r, "Draw", 65e4, 1e6) - av(r, "P2", 65e4, 1e6):+.4f}; poprawione {av(r, "D", 3e5, 65e4):+.4f} {av(r, "D", 65e4, 1e6):+.4f}')
CHS = ('F0', 'F1'); R = {}; W = {'P': (5e4, 2e5)}
# (2) The corrected level drifts like the fine-structure slope times Lcm (found after the runs).  Ratio per tenth; line in early windows (small Lcm) and with 21 600 MHz * Lcm removed (slope of 1104, not fitted).
for g in 'NK':
    for c in CHS:
        r = R[f'{g}_{c}'] = rd(f'{g}_{c}', 1.); r['Lcm'] = r['x'] * 0
        ls = open(os.path.join(RUNS, f'{g}_{c}.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; i = hd.index('Lcm'); r['Lcm'] = np.array([float(l.split()[i]) for l in ls if l and l[0].isdigit()])
        r['Dx'] = r['D'] - 21600 * r['x']; t = r['t']; T = t[-1]; m = lambda q, j: r[q][(t >= j * T / 10) & (t < (j + 1) * T / 10)].mean()
        pr(f'{g} {c}: (D - 21600 x) - tenth 1, over (Lcm - tenth 1), MHz per unit: ' + ' '.join(f"{(m('Dx', j) - m('Dx', 1)) / (m('Lcm', j) - m('Lcm', 1)):.0f}" for j in range(2, 10)))
R['P_F0'], R['P_F1'] = rd('P_F0', 2.), rd('P_F1', 2.)
for c in CHS: R['P_' + c]['Lcm'] = 0
for g in 'NK':
    for c in CHS:
        r = R[f'{g}_{c}']; r['D2'] = r['D'] - 21600 * r['Lcm']; base = lambda q, a, b: av(R['P_' + c], 'D', *W['P']) - av(r, q, a, b) - DIR[2] - R['P_' + c]['pr'] + r['pr']
        pr(f"{g} {c}: linia w oknach 20-120 / 50-250 / 100-300 tys. {base('D', 2e4, 12e4):+.4f} / {base('D', 5e4, 25e4):+.4f} / {base('D', 1e5, 3e5):+.4f} MHz (Lcm w tych oknach do {r['Lcm'][r['t'] <= 3e5].max():.1e});"
           f" z odjetym 21 600 Lcm, 300-1000 tys.: {base('D2', 3e5, 1e6):+.4f}, polowki {base('D2', 3e5, 65e4):+.4f} / {base('D2', 65e4, 1e6):+.4f} MHz")
