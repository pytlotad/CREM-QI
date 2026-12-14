# Audit 1076: job list (no trailing spaces).  Program ../section-1065/local1065.cpp (SPHI unset).  1073 k 1 line (channel Z) with KAPPA=0 KAPR=0,
# TEND=30000, N0 / E0 per orbit; names F_n{n}_L{2L}.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1073', 'runs', 'jobs1073.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.endswith('') and '_k10 ' in l][0]
t = x.split()[1:]
OR = ((3, 6, '0.0'), (3, 5, '0.5527707984'), (3, 4, '0.7453559925'), (3, 3, '0.8660254038'), (2, 4, '0.0'), (2, 3, '0.6614378278'), (2, 2, '0.8660254038'))
out = []
for n, L2, e0 in OR:
    rep = {'KAPPA': 'KAPPA=0', 'KAPR': 'KAPR=0', 'TEND': 'TEND=30000', 'N0': f'N0={n}.00', 'E0': f'E0={e0}'}
    out.append(' '.join([f'F_n{n}_L{L2}'] + [rep.get(a.split('=')[0], a) for a in t]))
print('\n'.join(out))
