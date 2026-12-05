# Audit 921 (psi / chi vs EM forces and torques, print only): job list (no trailing spaces).  Program local921.cpp.
# K: FEM 0 controls = 920 K lines (1S q 10 k 1, PCOR 0); P: 920 P lines of (1, 1/2) k 1 at q 10 / 30 / 100 and (2, 1/2) k 4 at q 10, + FEM=1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J920 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-920', 'runs', 'jobs920.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
L = [x + ' FEM=0' for x in J920 if x.startswith('K_')]
L += [x + ' FEM=1' for x in J920 if x.split()[0].startswith('P_') and (x.split()[0].endswith('_n1_L1_q10_k10') or x.split()[0].endswith('_n1_L1_q30_k10')
      or x.split()[0].endswith('_n1_L1_q100_k10') or x.split()[0].endswith('_n2_L1_q10_k40'))]
print('\n'.join(L))
