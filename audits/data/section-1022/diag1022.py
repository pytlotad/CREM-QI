# Audit 1022 POST HOC: step convergence of (B) for the two eccentric Langer orbits (n 2 l 0, n 3 l 0; L = 1/2).
import importlib.util, sys, io, contextlib
spec = importlib.util.spec_from_file_location('p', 'p1022.py'); src = open('p1022.py').read().split("A = B = C = Dd = True")[0]
ns = {}; exec(src, ns)
for n, N in ((2, 200000), (2, 2000000), (3, 200000), (3, 2000000), (3, 20000000)):
    p3, rad, c = ns['orbit'](n, 0.5, N)
    print('n %d l 0 L 0.5 N %9d: P3/2pi %.10f (n %d, roznica %+.1e)  radial %.10f (n_r + 1/2 %.1f, roznica %+.1e)  domkn. %.0e' % (n, N, p3, n, p3 - n, rad, n - 0.5, rad - (n - 0.5), c))
