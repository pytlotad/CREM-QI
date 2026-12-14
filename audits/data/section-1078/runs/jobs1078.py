# Audit 1078: job list (no trailing spaces).  Program ../section-1065/local1065.cpp (SPHI unset).  7 lines of ../section-1076/runs/jobs1076.py
# with H=0.0025 (default 0.005, not set in 1076); names H_n{n}_L{2L}.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L76 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1076', 'runs', 'jobs1076.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
out = []
for x in L76:
    t = x.split(); assert t[0].startswith('F_') and not any(a.startswith('H=') for a in t[1:])
    out.append(' '.join(['H' + t[0][1:]] + t[1:] + ['H=0.0025']))
print('\n'.join(out))
