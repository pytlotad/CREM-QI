# Audit 1112: rules H1112d, j, e, s, k, f (prereg1112.txt).  python3 -B ana1112.py [env RUNS = shift runs; A11 = unpacked runs of 1111; A04 = unpacked runs of 1104 (report)]
# Corrected reading: J_orb = J_tot + Lcm p, p = (|dtheta| - 2 pi) / 2 pi (column dtheta-2pi): local1107.cpp (J = Ac / 2 pi - Lc p) subtracts Lc p with the lab Lc (with Lcm).  Line as in ana1111.py with J_orb.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); H = {}; pr = lambda t: print(t, flush=True)
p = os.path.join(D, '..', 'section-1097', 'ana1097.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('REF', ''); exec(s[s.index('import os'):s.index('def read(')].replace("H = {}; pr = lambda s: print(s, flush=True)", '')); VP = .0112
def cols(path):
    ls = open(path).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['m1'] = float([l for l in ls if l.startswith('# 871')][0].split(' MS1 ')[1].split()[0]); c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
def rd(path, L0, fix):
    c = cols(path); J = c['J_tot'] + (c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi) if fix else 0); b = slice(2, 22); k = mu / 8; dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], x=c['L'] - c['Lcm'] - L0, D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), pr=PR(2, L0, c['m1']), ok=c['ok'])
def av(r, q, a, b, p=4): u = (r['t'] >= a) & (r['t'] <= b); w = np.sin(np.pi * (r['t'][u] - a) / (b - a)) ** p; return float((w * r[q][u]).sum() / w.sum())
# (1) shift runs
R = {k: cols(os.path.join(RUNS, k + '.txt')) for k in ('O_F0', 'X_F0', 'M_F0', 'Y_F0', 'O_F1', 'Y_F1')}; H['h'] = all(c['ok'] for c in R.values()); dd = []; dj = []
for k in ('X_F0', 'M_F0', 'Y_F0', 'Y_F1'):
    a, b = R['O_' + k[2:]], R[k]; n = min(len(a['t']), len(b['t'])); g = lambda q, c: c[q][:n]
    d = max(float(np.abs(g(q, b) - g(q, a)).max()) for q in ('t', 'rmin', 'rmax', 'EJs', 'Px', 'Py', 'Phi1')); dx = float(np.abs((g('L', b) - g('Lcm', b)) - (g('L', a) - g('Lcm', a))).max()); dd.append(max(d, dx))
    q = g('dtheta-2pi', a) / (2 * math.pi); dL = g('Lcm', b) - g('Lcm', a); dJ = g('J_tot', b) - g('J_tot', a); res = float(np.abs(dJ + q * dL).max()); dj.append(res)
    pr(f"{k}: ruch: najwieksza roznica (t, rmin, rmax, EJs, Px, Py, Phi1) {d:.1e}, x {dx:.1e} | Lcm przesuniete o {dL.mean():+.3e}, J_tot o {dJ.mean():+.3e}; dJ / dLcm {np.mean(dJ / dL):+.4e} (-p {-q.mean():+.4e}, -alpha^2/2 {-.5 / 137 ** 2:+.4e}); reszta po poprawce {res:.1e}")
H['d'] = max(dd) <= 1e-10; H['j'] = max(dj) <= 1e-11
# (2) line of 1111 with the corrected reading
A11 = os.environ.get('A11'); V = {}; W = (3e5, 1e6)
if A11:
    for fix in (0, 1):
        Q = {f'{g}_{c}': rd(os.path.join(A11, f'{g}_{c}.txt'), 2. if g == 'P' else 1., fix) for g in 'NKP' for c in ('F0', 'F1')}
        for g in 'NK':
            for c in ('F0', 'F1'):
                u, d = Q['P_' + c], Q[f'{g}_{c}']; ln = lambda a, b: av(u, 'D', 5e4, 2e5) - av(d, 'D', a, b) - DIR[2] - u['pr'] + d['pr']; v = ln(*W)
                t = DIR[2] + AE(2, 2., .5) - AE(2, 1., -.5) + u['pr'] - d['pr'] + v
                if fix: V[g, c] = (v, ln(3e5, 65e4), ln(65e4, 1e6))
                pr(f"1111 {g} {c} {'POPRAWIONY' if fix else 'dawny    '}: odchylka {v:+.4f} MHz = {v * 4.135667696e-3:+.1e} ueV (z V_psi {v + VP:+.4f}); polowki {ln(3e5, 65e4):+.4f} / {ln(65e4, 1e6):+.4f}; okna 50-250 / 100-300 tys. {ln(5e4, 25e4):+.4f} / {ln(1e5, 3e5):+.4f}; {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
    H['e'] = all(abs(V['N', c][0]) <= .05 and abs(V['N', c][1] - V['N', c][2]) <= .02 for c in ('F0', 'F1')); H['s'] = all(abs(V['N', c][0]) <= .015 for c in ('F0', 'F1'))
    H['k'] = all(abs(V['K', c][0]) <= .25 for c in ('F0', 'F1')); H['f'] = all(abs(V[g, 'F0'][0] - V[g, 'F1'][0]) <= .02 for g in 'NK')
# (3) report: 1104 P12 / P32 (H 0.005, 200 000) with the corrected reading
A04 = os.environ.get('A04')
if A04:
    for c in ('F0', 'F1'):
        for fix in (0, 1):
            u, d = rd(os.path.join(A04, f'P32_{c}.txt'), 2., fix), rd(os.path.join(A04, f'P12_{c}.txt'), 1., fix); m = len(d['t']); A = []
            for i in range(1, 10): a, b = d['t'][int(i * m / 10)], d['t'][min(m - 1, int((i + 1) * m / 10))]; A.append((av(d, 'x', a, b, 0), av(u, 'D', 5e4, 2e5) - av(d, 'D', a, b, 0) - DIR[2] - u['pr'] + d['pr']))
            A = np.array(A); f = np.polyfit(A[:, 0], A[:, 1], 1); pr(f"1104 P {c} {'POPRAWIONY' if fix else 'dawny    '}: linia = {f[1]:+.4f} + ({f[0]:+.0f} MHz) x; rozrzut {np.std(A[:, 1] - np.polyval(f, A[:, 0])):.3f} MHz")
for q in 'hdjeskf':
    if q in H: pr(f"H1112{q}: {'TAK' if H[q] else 'NIE'}")
