# Audit 916 (lock limits 909-912 with EEV): job list = ../section-910/runs/jobs910.py without state (2, 1/2) (90) + ../section-911/runs/jobs911.py (45),
# each line + EEV=1 (print only).  Program ../section-915/local915.cpp.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); run = lambda a: subprocess.run([sys.executable, os.path.join(D, '..', '..', a, 'runs', f"jobs{a[-3:]}.py")], capture_output=True, text=True, check=True).stdout.split('\n')
L = [x for x in run('section-911') if x.strip()] + [x for x in run('section-910') if x.strip() and '_n2_L1_' not in x]
print('\n'.join(x.rstrip() + ' EEV=1' for x in L))
