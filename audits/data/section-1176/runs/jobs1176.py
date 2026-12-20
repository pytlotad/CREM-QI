# Audit 1176: 1168 lines XN_F0 / XN_F1 (2P1/2, fictitious pair M1 = 50) with the single change XRET=1 -> XRET=0.
# usage: jobs1176.py NAME(XN_F0|XN_F1) TEND N0
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
name, tend, n0 = sys.argv[1], sys.argv[2], sys.argv[3]
l = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1168', 'runs', 'jobs1168.py'), name, tend, n0], capture_output=True, text=True, check=True).stdout.strip()
assert l.count(' XRET=1 ') == 1; print(l.replace(' XRET=1 ', ' XRET=0 '))
