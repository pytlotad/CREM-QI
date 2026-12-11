#!/usr/bin/env python3
# Audit 1000 POST HOC: van Hoof et al. (2014) table 2 read from the PDF (columns log eps_i, rows log w); prereg pair (10, 1) was misquoted.
import sys; sys.argv=['x']
exec(open('p1000.py').read().split('print("== H1000t')[0])
tab = [(1.0, 10.0, 0.97004), (1.0, 1e-8, 10.550), (1e-8, 1.0, 1.1040), (1e-8, 1e-8, 1.0011), (1e-1, 1.0, 1.1290), (1e-2, 1e-2, 1.1053),
       (1e-4, 1e-4, 1.0238), (1e-3, 1e2, 0.51462), (1.0, 1e3, 0.19905), (1e-1, 1e-3, 2.4589)]
n = 0
for ei, w, ref in tab:
    g = g_exact(ei, w).real; ok = abs(g / ref - 1) <= 1e-3; n += ok
    print(f"eps_i {ei:.0e} w {w:.0e}: g {g:.6f} ref {ref}  {'TAK' if ok else 'NIE'}")
print(f"POST HOC: {n}/{len(tab)}")
