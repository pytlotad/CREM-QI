# Audit 1121: 4 runs of local1121 (= local1107 + print-only torque map): jobs W0250, W0500 of 1120 (2P1/2, Z1 + Z2, SRET 0) with MAPB 720, MAPT0 10 000, TEND 30 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1120', 'runs', 'jobs1120.py')], capture_output=True, text=True, check=True).stdout.splitlines()
for l in o:
    if l.startswith(('W0250', 'W0500')): print(l + ' MAPB=720 MAPT0=10000 TEND=30000')
