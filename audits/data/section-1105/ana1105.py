# Audit 1105: rules H1105h, j, l, e, g, s (prereg1105.txt).  F=<force1102.cpp compiled> python3 -B ana1105.py [env RUNS; LINE=1: only the line at GAM 1e-5]
import os, math
D5 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D5, 'out', 'runs')); H = {}
# (1) settled 2P line at U0 2e-7, W 0.25 (model of 1102 / 1103): mech + V_psi
P = os.path.join(D5, '..', 'section-1102', 'ana1102.py'); s = open(P).read(); __file__ = P; exec(s[:s.index('if DRY:')]); H = {}
def lk(U, g, W, L0):
    src = s[s.index('def lock(a):'):s.index('def mp_(')].replace('1 + 3.1e-8 - (.04 * g if form == 0 else 0)', repr(L0)); ns = dict(globals()); exec(src, ns); return ns['lock']((1, U, U, g, W))
L = 1.; X = {}; U = 2e-7
for g in (1e-5,) if os.environ.get('LINE') else (1e-5, 2e-5, 3e-5, 6e-5, 1e-4):
    r = lk(U, g, .25, L); L = 1 + r['L'] if r else L
    if not r: pr(f"linia GAM {g:.0e}: BLAD"); X[g] = (False, 9.); continue
    V = -HA * U * (r['c'][0] - 1); d = r['dev'] + V; X[g] = (r['ok'], d); pr(f"linia 2P, U0 2e-7, GAM {g:.0e}: {'blokada' if r['ok'] else 'BRAK BLOKADY'} L - 1 {r['L']:+.2e} krok {r['r']:+.0e} | mech {r['dev']:+.2e} + V_psi {V:+.2e} = {d:+.2e} MHz = {d * 4.135667696e-3:+.1e} ueV | GAM / pi {g / math.pi / AT / 1e6:.2e} MHz")
if os.environ.get('LINE'): raise SystemExit
# (2) runs
def cols(nm):
    ls = open(os.path.join(RUNS, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    return {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls)
R = {f'{a}_{c}': cols(f'{a}_{c}') for a in ('G1', 'G3', 'G10', 'S') for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); E = {}
pr('L - 1 w dziesieciu rownych czesciach biegu; srednie z ostatniej 1/5')
for k, (c, ok) in R.items():
    m = len(c['t']); w = slice(int(.8 * m), m); E[k] = (c['J_tot'][w].mean() - 2, c['L'][w].mean() - 1); pr(f"  {k}: " + ' '.join(f"{c['L'][int(i * m / 10):int((i + 1) * m / 10)].mean() - 1:+.4f}" for i in range(10)) + f" | J - 2 {E[k][0]:+.1e} L - 1 {E[k][1]:+.2e} odch. std {c['L'][w].std():.0e} | {'ok' if ok else 'STOP'}")
lok = {a: all(abs(E[f'{a}_{c}'][1]) <= .003 for c in ('F0', 'F1')) for a in ('G1', 'G3', 'G10', 'S')}; gm = {'G1': 1e-5, 'G3': 3e-5, 'G10': 1e-4}; eok = {a: X[g][0] and abs(X[g][1]) <= .015 for a, g in gm.items()}
for a in gm: pr(f"GAM {gm[a]:.0e}: L wraca {'TAK' if lok[a] else 'NIE'}, linia {'TAK' if eok[a] else 'NIE'}")
H['j'] = all(abs(v[0]) <= .002 for v in E.values()); H['l'] = lok['G10']; H['e'] = all(eok.values()); H['g'] = any(lok[a] and eok[a] for a in gm); H['s'] = lok['S']
for q in 'hjlegs': pr(f"H1105{q}: {'TAK' if H[q] else 'NIE'}")
