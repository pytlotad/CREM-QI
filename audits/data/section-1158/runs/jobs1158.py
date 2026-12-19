# Audit 1158: track-1116 2P at W = a0/(2 mu) (1157 setting) with U0 (psi and chi) = 1e-7 (A) and 1e-6 (B) Ha instead of 2e-7.  local1107 unchanged.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1157', 'runs', 'jobs1157.py')], capture_output=True, text=True, check=True).stdout.splitlines()
assert len(L) == 4
for tag, u in (('A', '1e-07'), ('B', '1e-06')):
    for l in L:
        assert l.count(' KAPPA=-2e-07 ') == 1 and l.count(' KAPR=-2e-07 ') == 1, l[:30]
        print(tag + l.replace(' KAPPA=-2e-07 ', ' KAPPA=-' + u + ' ').replace(' KAPR=-2e-07 ', ' KAPR=-' + u + ' '))
