# Audit 1093: 4 elliptic lines (3D3/2, F0 / F1, k 0.5 / 1) of ../../section-1092/runs/jobs1092.py + XROT=1.  3D5/2: 1092 archive (circular orbit:
# measured precession 0, chi frame does not turn; J, L identical in all printed digits over the test run).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1092', 'runs', 'jobs1092.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l.startswith('H3_')]
assert len(x) == 4; print('\n'.join(l + ' XROT=1' for l in x))
