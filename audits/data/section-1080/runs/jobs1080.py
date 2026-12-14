# Audit 1080: job list.  Program ../local1080.cpp (EAVG 1).  7 lines of ../../section-1076/runs/jobs1076.py + EAVG=1: A_* at H 0.005 (default), B_* at H=0.0025.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1076', 'runs', 'jobs1076.py')], capture_output=True, text=True, check=True).stdout.split('\n')
x = [l.rstrip() for l in x if l.strip()]; assert len(x) == 7
out = [l.replace('F_', 'A_', 1) + ' EAVG=1' for l in x] + [l.replace('F_', 'B_', 1) + ' EAVG=1 H=0.0025' for l in x]
print('\n'.join(out))
