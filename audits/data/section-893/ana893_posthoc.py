# Audit 893 POST HOC (after results, not a rule): energy at the cycle event vs action averaged over the cycle under dissipation --
# offset (dE/dt) T / 2; R_J corrected = R_J - (dE/dt) T / 2.  Uses ana893.py functions unchanged.
import os, sys, io, contextlib, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
with contextlib.redirect_stdout(io.StringIO()): import ana893 as A
for k, r in sorted(A.R.items()):
    h, c = A.load(os.path.join(A.O, k + '.txt')); s = c['k'] >= 2; T = np.diff(c['t'][s]).mean(); off = r['dEdt'] * T / 2
    print(f"  {k:12s} T {T:8.3f}  R_J - R_ref {r['RJ'] - r['Rr']:+.3e}  (dE/dt) T/2 {off:+.3e}  R_J,popr / R_ref {(r['RJ'] - off) / r['Rr']:.5f}")
