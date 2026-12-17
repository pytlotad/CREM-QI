# Audit 1108: rules H1108h, o, n, r, k, f (prereg1108.txt).  python3 -B ana1108.py [env RUNS].  x = L - Lcm - 1: relative orbital angular momentum (Lcm = cycle mean of X_cm x P).
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); H = {}; pr = lambda s: print(s, flush=True)
def rd(p):
    ls = open(p).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    return {h: a[:, i] for i, h in enumerate(hd)}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls)
R = {f'{a}_{c}': rd(os.path.join(RUNS, f'{a}_{c}.txt')) for a in 'DNM' for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); T = {k: v[0]['t'][-1] for k, v in R.items()}
def av(k, q, a, b): c = R[k][0]; w = (c['t'] >= a) & (c['t'] < b); return float((c[q] if isinstance(q, str) else q(c))[w].mean())
x = lambda c: c['L'] - c['Lcm'] - 1; P = lambda c: np.hypot(c['Px'], c['Py'])
for k in R:
    pr(f"{k}: {'ok' if R[k][1] else 'STOP'}; dziesiate czesci biegu: L - 1 | Lcm | x = L - Lcm - 1 (x 1e-6) | |P| (x 1e-4) | J - 2 (x 1e-6)")
    for i in range(10): a, b = T[k] * i / 10, T[k] * (i + 1) / 10; pr(f"   {a:8.0f} {1e6 * av(k, lambda c: c['L'] - 1, a, b):+10.2f} {1e6 * av(k, 'Lcm', a, b):+9.2f} {1e6 * av(k, x, a, b):+10.2f} {1e4 * av(k, P, a, b):7.2f} {1e6 * av(k, lambda c: c['J_tot'] - 2, a, b):+8.2f}")
last = lambda k, q, i=9: av(k, q, T[k] * i / 10, T[k] * (i + 1) / 10 + 1)
H['o'] = all(last(k, 'Lcm') >= 5e-5 and abs(last(k, x)) <= .1 * last(k, 'Lcm') for k in R if k[0] in 'DN')
n = {c: av(f'N_{c}', 'Lcm', .4 * T['D_F0'], .5 * T['D_F0']) / av(f'D_{c}', 'Lcm', .4 * T['D_F0'], .5 * T['D_F0']) for c in ('F0', 'F1')}; pr(f'Lcm N / D w tym samym czasie (4/10 - 5/10 biegu D): {n}'); H['n'] = all(abs(v - 1) <= .1 for v in n.values())
H['r'] = all(abs(last(f'D_{c}', x, i)) <= 5e-6 for c in ('F0', 'F1') for i in (8, 9)); pr('x * (-21 600 MHz) w ostatniej 1/10: ' + ', '.join(f"{k} {-21600 * last(k, x):+.4f} MHz = {-21600 * last(k, x) * 4.135667696e-3:+.1e} ueV" for k in R))
m = {c: [av(f'M_{c}', q, .8 * T['M_F0'], T['M_F0']) / av(f'N_{c}', q, .8 * T['M_F0'], T['M_F0']) for q in ('Lcm', P)] for c in ('F0', 'F1')}; pr(f'M / N w ostatniej 1/5 biegu M: [Lcm, |P|] {m}'); H['k'] = all(abs(v[0]) <= .25 for v in m.values())
H['f'] = all(abs(last(f'{a}_F0', x) - last(f'{a}_F1', x)) <= 2e-6 for a in 'DNM')
for q in 'hornkf': pr(f"H1108{q}: {'TAK' if H[q] else 'NIE'}")
