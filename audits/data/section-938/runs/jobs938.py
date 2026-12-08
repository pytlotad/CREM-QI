# Audit 938: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Lines P of 923, 1S q 10.
# Order: H4 (p-Ps / o-Ps k 0.5 and 2, H 0.00125; k 1 at H4 is in archive 929), K (p-Ps q 10 k 1 at H).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = [x for x in J923 if x.startswith('P_P_P_') and '_n1_L1_q10_' in x.split()[0]]
L = [f"H4_{x} H=0.00125" for x in P if not x.split()[0].endswith('_k10')]
L += ['K_' + x for x in P if x.split()[0] == 'P_P_P_pPs_n1_L1_q10_k10']
print('\n'.join(L))
