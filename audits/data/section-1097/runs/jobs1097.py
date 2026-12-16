# Audit 1097: H2_* = 2P1/2 lines G5_A of ../../section-1096/runs/jobs1096.py with H 0.0025 (4 runs);  H3_* / H5_* = 3D3/2 / 3D5/2 lines of section-1092 with XROT 2,
# RCOR 0, AEPSI 2, JDIG 1, TEND 240000 (8 runs; 1093: settled after ~180000).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); g = lambda p: subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', *p)], capture_output=True, text=True, check=True).stdout.splitlines()
a = ['H2_' + l.strip()[5:] + ' H=0.0025' for l in g(('section-1096', 'runs', 'jobs1096.py')) if l.startswith('G5_A_')]; b = []
for l in g(('section-1092', 'runs', 'jobs1092.py')):
    t = [x for x in l.split() if not x.startswith(('RCOR=', 'TEND='))]; b.append(' '.join(t + ['RCOR=0', 'XROT=2', 'AEPSI=2', 'JDIG=1', 'TEND=240000']))
assert len(a) == 4 and len(b) == 8; print('\n'.join(a + sorted(b)))
