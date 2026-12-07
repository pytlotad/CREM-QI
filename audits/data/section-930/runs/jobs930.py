# Audit 930: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Ps lines P of 923 (RCOR 1).
# Order: P4 (1S, H 0.00125, without q 10 k 1, 16), S4 (2S, H 0.00125, 18), K (2S p-Ps q 10 k 4 at H, 1), S2 (2S, H 0.0025, 18).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
PS = [x for x in J923 if x.startswith('P_P_P_')]
P1 = [x for x in PS if '_n1_' in x.split()[0]]; P2 = [x for x in PS if '_n2_' in x.split()[0]]
L = ['P4_' + x + ' H=0.00125' for x in P1 if not x.split()[0].endswith('_q10_k10')]
L += ['S4_' + x + ' H=0.00125' for x in P2]
L += ['K_' + x for x in P2 if x.split()[0] == 'P_P_P_pPs_n2_L1_q10_k40']
L += ['S2_' + x + ' H=0.0025' for x in P2]
print('\n'.join(L))
