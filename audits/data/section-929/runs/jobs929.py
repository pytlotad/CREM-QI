# Audit 929: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Lines P of 923 (RCOR 1) for (1, 1/2).
# Order: H4 (q 10 k 1, H 0.00125, 5), K (1S Z q 10 k 1 at H, 1), H2 (q 10 / 30 / 100, k 0.5 / 1 / 2, H 0.0025, 45).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P1 = [x for x in J923 if x.startswith('P_') and '_n1_' in x.split()[0]]
L = ['H4_' + x + ' H=0.00125' for x in P1 if x.split()[0].endswith('_q10_k10')]
L += ['K_' + x for x in P1 if x.split()[0] == 'P_Q_H_Z_n1_L1_q10_k10']
L += ['H2_' + x + ' H=0.0025' for x in P1]
print('\n'.join(L))
