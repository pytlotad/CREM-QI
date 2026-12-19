# Audit 1163: track-1116 2P (1157 lines) with U0 (psi and chi) = 1e-8 (C) and 0 (Z) Ha; W, DX from WAUTO 1 (local1159).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1157', 'runs', 'jobs1157.py')], capture_output=True, text=True, check=True).stdout.splitlines()
assert len(L) == 4
for tag, u in (('C', '-1e-08'), ('Z', '0')):
    for l in L:
        for a, b in ((' KAPPA=-2e-07 ', ' KAPPA=' + u + ' '), (' KAPR=-2e-07 ', ' KAPR=' + u + ' '), (' W=0.5 DX=0.1 ', ' WAUTO=1 ')):
            assert l.count(a) == 1, (a, l[:30]); l = l.replace(a, b)
        print(tag + l)
