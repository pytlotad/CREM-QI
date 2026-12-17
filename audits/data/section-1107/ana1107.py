# Audit 1107: rules H1107h, j, e, g, q, f (prereg1107.txt).  F=<compiled force1107.cpp, runs/mk1107.py> python3 -B ana1107.py [env RUNS]
import os
D7 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D7, 'out', 'runs'))
P = os.path.join(D7, '..', 'section-1102', 'ana1102.py'); s = open(P).read(); __file__ = P; exec(s[:s.index('if DRY:')]); H = {}
# (1) settled 2P line at W 0.25, GAM 1 / (2 tau), U0 2e-7 (window of 1103)
def lk(U, g, W, L0):
    src = s[s.index('def lock(a):'):s.index('def mp_(')].replace('1 + 3.1e-8 - (.04 * g if form == 0 else 0)', repr(L0)); ns = dict(globals()); exec(src, ns); return ns['lock']((1, U, U, g, W))
X = {}
for b in ('0', '0.0004', '0.0008', '0.005'):
    os.environ['BETA'] = b; L = 1.
    for g in (1e-5, 1e-6, 1e-7, GA): r = lk(2e-7, g, .25, L); L = 1 + r['L']
    V = -HA * 2e-7 * (r['c'][0] - 1); d = r['dev'] + V; X[b] = (r['ok'], d); pr(f"BETA {b}: {'blokada' if r['ok'] else 'BRAK'} L - 1 {r['L']:+.2e} J - 2 {r['J']:+.1e} | linia mech {r['dev']:+.2e} + V_psi {V:+.2e} = {d:+.2e} MHz = {d * 4.135667696e-3:+.1e} ueV")
H['e'] = X['0.0008'][0] and abs(X['0.0008'][1]) <= .015
# (2) runs
def cols(nm):
    ls = open(os.path.join(RUNS, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    return {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls) and any(l.startswith('# 1107 BETA 8.0') for l in ls)
G = ('S2', 'S3', 'T3', 'Q'); R = {f'{a}_{c}': cols(f'{a}_{c}') for a in G for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); E = {}
pr('L - 1 w dziesieciu rownych czesciach biegu; srednie z ostatniej 1/5')
for k, (c, ok) in R.items():
    m = len(c['t']); w = slice(int(.8 * m), m); E[k] = (c['J_tot'][w].mean() - 2, c['L'][w].mean() - 1); pr(f"  {k}: " + ' '.join(f"{c['L'][int(i * m / 10):int((i + 1) * m / 10)].mean() - 1:+.4f}" for i in range(10)) + f" | J - 2 {E[k][0]:+.1e} L - 1 {E[k][1]:+.2e} odch. std {c['L'][w].std():.0e} | {'ok' if ok else 'STOP'}")
lok = {a: all(abs(E[f'{a}_{c}'][1]) <= .003 for c in ('F0', 'F1')) for a in G}; pr('L wraca: ' + ', '.join(f"{a} {'TAK' if v else 'NIE'}" for a, v in lok.items()))
H['j'] = all(abs(v[0]) <= .002 for v in E.values()); H['g'] = H['e'] and lok['S2'] and lok['S3'] and lok['T3']; H['q'] = lok['Q']; H['f'] = all(abs(E[f'{a}_F0'][1] - E[f'{a}_F1'][1]) <= .001 for a in ('S2', 'S3', 'T3'))
for q in 'hjegqf': pr(f"H1107{q}: {'TAK' if H[q] else 'NIE'}")
