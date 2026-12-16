# Audit 1095: k 0.5 lines A (2P1/2) and D (2P3/2) of ../../section-1094/runs/jobs1094.py, F0 / F1, with AEPSI 1 (names 1_...) and AEPSI 2 (names 2_...).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1094', 'runs', 'jobs1094.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l[0] in 'AD' and l.split()[0].endswith('k05')]
assert len(x) == 4; print('\n'.join(f'{a}_{l} AEPSI={a}' for a in (2, 1) for l in x))
