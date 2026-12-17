# Audit 1110, POST HOC: how far the mean of x = L - Lcm - 1 depends on the averaging window.  python3 -B post1110.py [env RUNS].  Model point -7.83e-7.
# Weights: Hann (sin^2) and Hann^2 (sin^4, stronger side-lobe suppression).  Last block: spectrum of x - fit in the blind half.
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); pr = lambda s: print(s, flush=True)
def rd(p):
    ls = open(p).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; i = [hd.index(h) for h in ('t', 'L', 'Lcm', 'J_tot')]
    return np.array([[float(l.split()[j]) for j in i] for l in ls if l and l[0].isdigit()]).T
W = [(250, 500), (300, 500), (500, 750), (750, 1000), (500, 1000), (600, 1000), (700, 1000), (800, 1000), (500, 900), (550, 950)]
for k in ('Z_F0', 'Z_F1', 'Y_F0', 'Y_F1'):
    t, L, C, J = rd(os.path.join(RUNS, k + '.txt')); x = L - C - 1; pr(f'{k}: okno (tys.)  Hann  Hann^2  (x 1e-6)')
    for a, b in W:
        u = (t >= a * 1e3) & (t <= b * 1e3); s = np.sin(np.pi * (t[u] - a * 1e3) / (b - a) / 1e3) ** 2; pr(f'   {a}-{b}  {1e6 * (s * x[u]).sum() / s.sum():+.2f}  {1e6 * (s * s * x[u]).sum() / (s * s).sum():+.2f}')
    u = t >= 5e5; y = x[u] - x[u].mean(); n = len(y); f = np.abs(np.fft.rfft(y * np.hanning(n))) * 4 / n; q = np.argsort(f)[::-1][:4]; T = t[u][-1] - t[u][0]
    pr('   najsilniejsze skladowe w 500-1000 (okres tys., amplituda 1e-6): ' + ', '.join(f'{T / max(i, 1) / 1e3:.2f}: {1e6 * f[i]:.1f}' for i in q)
       + f'; wolne (okres > 60 tys.): {1e6 * f[1:9].max():.2f}; std x {1e6 * y.std():.1f}; Lcm(500, 1000 tys.) {C[u][0]:+.3e} {C[-1]:+.3e}')
