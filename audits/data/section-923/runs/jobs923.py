# Audit 923 (chi clock with the precession correction RCOR): job list (no trailing spaces).  Program local923.cpp.
# K: RCOR 0 controls = 922 P lines of (1, 1/2) q 10 k 1, names K_<922 name>; P: 922 P lines + RCOR=1 (90).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J922 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-922', 'runs', 'jobs922.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P922 = [x for x in J922 if x.startswith('P_')]
L = ['K_' + x + ' RCOR=0' for x in P922 if x.split()[0].endswith('_n1_L1_q10_k10')]
L += [x + ' RCOR=1' for x in P922]
print('\n'.join(L))
