# Audit 1258 POST HOC: scan of the effective phase advance Omega (0-40, step 0.02) minimising S per set; run from section-1258.
import os, math, numpy as np, sys
sys.argv = ['x']; src = open('ana1258.py').read(); src = src[:src.index('RP = sets')]; __file__ = os.path.abspath('ana1258.py'); exec(src)
RP = sets('P', 100); RD = sets('D', 30)
for v, R in (('P', RP), ('D', RD)):
    for s, (a, _, _) in R.items():
        U1, th, U2, dt = a.T; po = TP * U2
        best = min(((S(np.mod(TP * U1 + om * th, TP), po), om) for om in np.arange(0, 40.001, 0.02)))
        P(f'post hoc {v} {s}: min S {best[0]:.3f} przy Omega {best[1]:.2f} (z preregu 10,30: {S(np.mod(TP * U1 + OM * th, TP), po):.3f})')
