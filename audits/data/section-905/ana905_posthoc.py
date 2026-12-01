# 905 POST HOC (po wynikach): biegi kappa = 0 (out/k0, te same zmienne co k 1, KAPPA 0) -- czy wyraz staly a jest dynamika bez blokady psi.
import glob, os, numpy as np
src = open('ana905.py').read(); ns = {}; exec(src.split('def pr(')[0], ns)
for p in sorted(glob.glob('out/k0/*.txt')):
    h, c, st = ns['parse'](open(p)); m = ns['meas'](h, c)
    print(f"{os.path.basename(p)[:-4]:20s} kappa 0: dJ {m['dJ']:.3e}, dL {m['dL']:+.3e}, kat J {m['ang']:.2e} rad, L_n {c['Ln'][0]:.9f} -> {c['Ln'][-1]:.9f}, EH {c['EH'][0]:.12f} -> {c['EH'][-1]:.12f} {st or ''}")
