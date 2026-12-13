# Audit 1069: job list (no trailing spaces).  Program ../section-1065/local1065.cpp unchanged.  1065 H3 / H1 SPHI lines moved to n = 3:
# N0=3.00, TEND=360000; H3 -> H5 (3D5/2, E0 0.0, L 3, n3_L6), H1 -> H3 (3D3/2, E0 0.7453559925, L 2, n3_L4).  C / K lines dropped.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L65 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1065', 'runs', 'jobs1065.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
MV = {'H3': ('H5', '0.0', '_n2_L4_', '_n3_L6_'), 'H1': ('H3', '0.7453559925', '_n2_L2_', '_n3_L4_')}
out = []
for x in L65:
    t = x.split(); ar = t[0].split('_')[0]
    if ar not in MV: continue
    pre, e0, a, b = MV[ar]; assert 'SPHI=1' in t and a in t[0]
    t = [{'N0': 'N0=3.00', 'E0': f'E0={e0}', 'TEND': 'TEND=360000'}.get(y.split('=')[0], y) for y in t[1:]]
    out.append(' '.join([pre + x.split()[0][2:].replace(a, b)] + t))
print('\n'.join(out))
