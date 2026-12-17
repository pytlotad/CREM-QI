# Audit 1104: rules H1104h, j, l, a, e, f (prereg1104.txt).  python3 -B ana1104.py [env RUNS]
import os, numpy as np
D4 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D4, 'out', 'runs')); P = os.path.join(D4, '..', 'section-1097', 'ana1097.py'); s = open(P).read(); __file__ = P; os.environ.setdefault('REF', ''); exec(s[:s.index('CH, KS =')]); H = {}; pr = lambda t: print(t, flush=True)
def cols(nm):
    ls = open(os.path.join(RUNS, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    return {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls)
R = {f'{g}_{c}': cols(f'{g}_{c}') for g in ('A', 'B', 'C', 'D', 'P12', 'P32') for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); E_ = {}
pr('bieg: srednie J, L w czterech piatych czesciach biegu i w ostatniej; <cos psi> na koncu')
for k, (c, ok) in R.items():
    m = len(c['t']); q = [slice(int(i * .2 * m), int((i + 1) * .2 * m)) for i in range(5)]; J, L = [c['J_tot'][z].mean() for z in q], [c['L'][z].mean() for z in q]; w = q[4]; E_[k] = (J[4], L[4], c['J_tot'][w].std(), c['L'][w].std())
    pr(f"  {k}: J " + ' '.join(f'{x:.6f}' for x in J) + ' | L ' + ' '.join(f'{x:.6f}' for x in L) + f" | odch. std J {E_[k][2]:.1e} L {E_[k][3]:.1e} | cos {c['Rread'][w].mean():.6f} | {'ok' if ok else 'STOP'}")
g = lambda n: [f'{a}_{c}' for a in n for c in ('F0', 'F1')]
H['j'] = all(abs(E_[k][0] - 2) <= .002 for k in g('ABCD')); H['l'] = all(abs(E_[k][1] - 1) <= .003 for k in g('BC')); H['a'] = all(abs(E_[k][1] - 1) <= .003 for k in g('AD')); H['f'] = all(abs(E_[a + '_F0'][1] - E_[a + '_F1'][1]) <= .001 for a in 'ABCD'); H['e'] = H['h']; ln = []
for ch in ('F0', 'F1'):
    u, d = read(RUNS, f'P32_{ch}', 2, 2., .5), read(RUNS, f'P12_{ch}', 2, 1., -.5); v = {k: u[k] - d[k] - DIR[2] - u['pr'] + d['pr'] for k in ('cor', 'raw')}; H['e'] &= abs(v['cor']) <= .25
    t = DIR[2] + (AE(2, 2., .5) - AE(2, 1., -.5)) * mu + u['pr'] - d['pr'] + v['cor']; ln.append(t)
    pr(f"linia U0 2e-7 {ch}: odchylka 2P3/2 - 2P1/2 od Diraca + a_e + protonu {v['cor']:+.3f} MHz (surowo {v['raw']:+.3f}) | 2P1/2 L - 1 {d['L']:+.2e} J - 2 {d['J']:+.2e}; 2P3/2 L - 2 {u['L']:+.2e} J - 2 {u['J']:+.2e} | {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
t = float(np.mean(ln)); pr(f"  srednia F: {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV; od pomiaru 10 969,045(15) {t - 10969.045:+.3f} MHz")
for q in 'hjlaef': pr(f"H1104{q}: {'TAK' if H[q] else 'NIE'}")
