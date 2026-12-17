# Audit 1106: rules H1106h, j, l, k, f, e, m (prereg1106.txt).  F=<compiled force1106.cpp, runs/mk1106.py> python3 -B ana1106.py [env RUNS]
import os
D6 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D6, 'out', 'runs'))
P = os.path.join(D6, '..', 'section-1102', 'ana1102.py'); s = open(P).read(); __file__ = P; exec(s[:s.index('if DRY:')]); H = {}
# (1) settled state at U0 2e-7, W 0.25, GAM 1 / (2 tau)
def lk(U, g, W, L0):
    src = s[s.index('def lock(a):'):s.index('def mp_(')].replace('1 + 3.1e-8 - (.04 * g if form == 0 else 0)', repr(L0)); ns = dict(globals()); exec(src, ns); return ns['lock']((1, U, U, g, W))
for m in '01':
    os.environ['MAS3'] = m; L = 1.
    for g in (1e-5, 1e-6, 1e-7, 3e-8, GA): r = lk(2e-7, g, .25, L); L = 1 + r['L']
    V = -HA * 2e-7 * (r['c'][0] - 1); d = r['dev'] + V; pr(f"chi {'GLADKA' if m == '1' else 'SKOKI '}: {'blokada' if r['ok'] else 'BRAK'} L - 1 {r['L']:+.2e} | linia mech {r['dev']:+.2e} + V_psi {V:+.2e} = {d:+.2e} MHz = {d * 4.135667696e-3:+.1e} ueV | 1 - <cos> chi {1 - r['c'][1]:.2e}")
H['e'] = r['ok'] and abs(d) <= .015 and 1 - r['c'][1] <= 1e-4
# (2) torque of chi on L off the target (J 2, prescribed orbit; cycle integral N_chi per unit U0 and per radial cycle)
def tq(a):
    m, g, L0 = a; x = [2, L0, mu, 137, -.5, k2, .25, .025, g, .3 * T, 15, .00125, 0, -1e-30, -1e-30]
    o = subprocess.run([os.environ['F']] + [repr(float(z)) for z in x] + ['2', '0', '1', '1'], capture_output=True, text=True, env={**os.environ, 'RCOR': '0', 'FORM': '1', 'MAS3': m}).stdout; return float(o.split(' Nc ')[1].split()[0])
Ls = (.97, .98, .99, .995, 1.005, 1.01, 1.02, 1.03); js = [(m, g, l) for g in (1e-4, 1e-5) for m in '01' for l in Ls]
with ThreadPoolExecutor(4) as ex: N = dict(zip(js, ex.map(tq, js)))
pr('N_chi przy L = ' + ' '.join(str(l) for l in Ls))
for g in (1e-4, 1e-5):
    for m in '01': pr(f"  GAM {g:.0e} {'gladka' if m == '1' else 'skoki '}: " + ' '.join(f"{N[m, g, l]:+.3e}" for l in Ls))
    pr('  iloraz gladka / skoki: ' + ' '.join(f"{N['1', g, l] / N['0', g, l]:+.3f}" for l in Ls))
H['m'] = all(abs(N['1', 1e-4, l]) <= abs(N['0', 1e-4, l]) / 3 for l in (.98, .99, 1.01, 1.02))
# (3) runs
def cols(nm):
    ls = open(os.path.join(RUNS, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    return {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls) and any(l == '# 1106 MAS 3' for l in ls)
R = {f'{a}_{c}': cols(f'{a}_{c}') for a in 'ABCG' for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); E = {}
pr('L - 1 w dziesieciu rownych czesciach biegu; srednie z ostatniej 1/5')
for k, (c, ok) in R.items():
    m = len(c['t']); w = slice(int(.8 * m), m); E[k] = (c['J_tot'][w].mean() - 2, c['L'][w].mean() - 1); pr(f"  {k}: " + ' '.join(f"{c['L'][int(i * m / 10):int((i + 1) * m / 10)].mean() - 1:+.4f}" for i in range(10)) + f" | J - 2 {E[k][0]:+.1e} L - 1 {E[k][1]:+.2e} odch. std {c['L'][w].std():.0e} | {'ok' if ok else 'STOP'}")
H['j'] = all(abs(v[0]) <= .002 for v in E.values()); H['l'] = all(abs(E[f'{a}_{c}'][1]) <= .003 for a in 'ABC' for c in ('F0', 'F1')); H['k'] = all(abs(E[f'G_{c}'][1]) <= .003 for c in ('F0', 'F1')); H['f'] = all(abs(E[f'{a}_F0'][1] - E[f'{a}_F1'][1]) <= .001 for a in 'ABCG')
for q in 'hjlkfem': pr(f"H1106{q}: {'TAK' if H[q] else 'NIE'}")
