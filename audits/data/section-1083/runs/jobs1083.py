# Audit 1083: job list.  1076 line F_n3_L6 (pure MODE 1, TEND 3e4) + EAVG=1 with N0 / E0 at the psi lock point of 1081; program ../../section-1080/local1080.cpp.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l.rstrip() for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1076', 'runs', 'jobs1076.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.startswith('F_n3_L6 ')][0]
V = (('Pc', '2.9998762', '0.0'), ('Pcp', '3.0001238', '0.0'), ('Pe1', '2.9997708', '0.7453104297'), ('Pe2', '2.9997708', '0.7451333672'))
out = []
for nm, n0, e0 in V:
    t = x.split()[1:]; t = [f'N0={n0}' if a.startswith('N0=') else f'E0={e0}' if a.startswith('E0=') else a for a in t]; out.append(' '.join([nm] + t + ['EAVG=1']))
print('\n'.join(out))
