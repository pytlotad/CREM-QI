# Audit 1110: 4 runs of local1107 (unchanged): jobs Z and Y of 1109 (BETA 0, U0 2e-6, start J 2.02 / 2.03, L 1) continued to TEND 1e6 (run again from the start).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1109', 'runs', 'jobs1109.py')], capture_output=True, text=True, check=True).stdout.splitlines()
for l in o:
    if l[0] in 'ZY': print(l + ' TEND=1000000')
