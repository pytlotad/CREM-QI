# Audit 1113: 4 runs of local1107 (unchanged): jobs N (2P1/2, tuned start) and P (2P3/2) of 1111 with half the step H 0.00125; N to TEND 300 000, P to 200 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1111', 'runs', 'jobs1111.py')], capture_output=True, text=True, check=True).stdout.splitlines()
for l in o:
    if l[0] in 'NP': print(l.replace('H=0.0025', 'H=0.00125').replace('TEND=1000000', 'TEND=300000'))
