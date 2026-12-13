# Audit 1066: H3 / H1 SPHI lines of jobs1065.py with KAPR = q * KAPPA(k 1), q 30 / 100 (names q30 / q100).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1065', 'runs', 'jobs1065.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
K1 = -2.001089234e-07; out = []
for q in (30, 100):
    for x in L:
        if not x.startswith(('H3_', 'H1_')): continue
        assert ' KAPR=-2.001089234e-06 ' in x and '_q10_' in x
        out.append(x.replace(' KAPR=-2.001089234e-06 ', f' KAPR={q * K1:.9e} ').replace('_q10_', f'_q{q}_'))
print('\n'.join(out))
