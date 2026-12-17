# Audit 1111: rules H1111h, j, n, l, e, s, k, f (prereg1111.txt).  python3 -B ana1111.py [env RUNS, SC = time scale for dry runs].
# Reading of 1097 per cycle: D_corr = EJs + mu / (2 J^2) - dE + (mu / n^3) dJ (dE = EJa - EJi, dJ = dJc, both minus their means over cycles 2 - 21) + (mu / n^3) MS1 Phi1 / 2 pi, only with
# the mean weighted by Hann^2 (sin^4) in time.  x = L - Lcm - L0.  Windows: N, K 300 - 1000 tys.; P (2P3/2) 50 - 200 tys.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); SC = float(os.environ.get('SC', 1)); H = {}; pr = lambda t: print(t, flush=True)
p = os.path.join(D, '..', 'section-1097', 'ana1097.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('REF', ''); exec(s[s.index('import os'):s.index('def read(')].replace("H = {}; pr = lambda s: print(s, flush=True)", '')); VP = .0112
def rd(nm, L0):
    ls = open(os.path.join(RUNS, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; m1 = float([l for l in ls if l.startswith('# 871')][0].split(' MS1 ')[1].split()[0])
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}; J = c['J_tot']; b = slice(2, 22); k = mu / 8
    dE, dJ = c['EJa'] - c['EJi'], c['dJc'].copy(); cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'] / SC, x=c['L'] - c['Lcm'] - L0, J=J - 2, D=HA * (c['EJs'] + mu / (2 * J * J) + k * m1 * c['Phi1'] / (2 * math.pi) - cm), cm=HA * cm, P2=HA * (c['Px'] ** 2 + c['Py'] ** 2) / 2 / 1837.15267343, pr=PR(2, L0, m1), ok=ls[-1].startswith('# END') and not any('STOP' in l for l in ls))
def av(r, q, a, b, p=4): u = (r['t'] >= a) & (r['t'] <= b); w = np.sin(np.pi * (r['t'][u] - a) / (b - a)) ** p; return float((w * r[q][u]).sum() / w.sum())
R = {f'{g}_{c}': rd(f'{g}_{c}', 2. if g == 'P' else 1.) for g in 'NKP' for c in ('F0', 'F1')}; H['h'] = all(r['ok'] for r in R.values()); V = {}; X = {}; CHS = ('F0', 'F1')
W = {'N': (3e5, 1e6), 'K': (3e5, 1e6), 'P': (5e4, 2e5)}
for k, r in R.items():
    T = r['t'][-1]; X[k] = av(r, 'x', *W[k[0]]); pr(f"{k}: {'ok' if r['ok'] else 'STOP'}; dziesiate czesci: x (1e-6) " + ' '.join(f"{1e6 * r['x'][(r['t'] >= i * T / 10) & (r['t'] < (i + 1) * T / 10)].mean():+.2f}" for i in range(10)))
    pr(f"   srednie x {X[k]:+.2e}, J - 2 {av(r, 'J', *W[k[0]]):+.2e}; najwieksze |x| w ostatniej polowie {np.abs(r['x'][r['t'] > T / 2]).max():.1e}; ruch atomu: P2/2M na koncu {r['P2'][-1]:.4f} MHz, odjeta poprawka {av(r, 'cm', *W[k[0]]):+.4f} MHz")
def line(g, c, a, b): u, d = R['P_' + c], R[f'{g}_{c}']; return av(u, 'D', *W['P']) - av(d, 'D', a, b) - DIR[2] - u['pr'] + d['pr']
for g in 'NK':
    q = []
    for c in CHS:
        v = V[g, c] = line(g, c, *W[g]); t = DIR[2] + (AE(2, 2., .5) - AE(2, 1., -.5)) + R['P_' + c]['pr'] - R[f'{g}_{c}']['pr'] + v; q.append(t)
        pr(f"linia {g} {c}: odchylka {v:+.4f} MHz = {v * 4.135667696e-3:+.1e} ueV (z V_psi {v + VP:+.4f}); polowki okna {line(g, c, 3e5, 65e4):+.4f} / {line(g, c, 65e4, 1e6):+.4f}; {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
        r = R[f'{g}_{c}']; u = (r['t'] >= 3e5) & (r['t'] <= 1e6); A = np.polyfit(r['x'][u], r['D'][u], 1); pr(f"   D(x): nachylenie {-A[0]:+.0f} MHz na jednostke L, odchylka przy x = 0: {av(R['P_' + c], 'D', *W['P']) - A[1] - DIR[2] - R['P_' + c]['pr'] + r['pr']:+.4f} MHz")
    t = float(np.mean(q)); pr(f"  {g} srednia F: {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV; od pomiaru 10 969,045(15) {t - 10969.045:+.3f} MHz")
sd = lambda k, a, b: float(R[k]['x'][(R[k]['t'] >= a) & (R[k]['t'] < b)].std())
for c in CHS: pr(f"K {c}: rozrzut x 100 - 400 tys. {sd('K_' + c, 1e5, 4e5):.2e}, 700 - 1000 tys. {sd('K_' + c, 7e5, 1e6):.2e}")
xm = {c: float(np.abs(R['N_' + c]['x'][R['N_' + c]['t'] >= 5e5]).max()) for c in CHS}
H['j'] = all(abs(av(R[k], 'J', *W[k[0]])) <= 1e-5 for k in R); H['n'] = all(v <= 5e-6 for v in xm.values())
H['l'] = all(abs(X['K_' + c]) <= 1.2e-5 and sd('K_' + c, 7e5, 1e6) < sd('K_' + c, 1e5, 4e5) for c in CHS)
H['e'] = all(abs(V['N', c]) <= .05 for c in CHS); H['s'] = all(abs(V['N', c]) <= .015 for c in CHS); H['k'] = all(abs(V['K', c]) <= .25 for c in CHS); H['f'] = all(abs(V[g, 'F0'] - V[g, 'F1']) <= .02 for g in 'NK')
for q in 'hjnleskf': pr(f"H1111{q}: {'TAK' if H[q] else 'NIE'}")
