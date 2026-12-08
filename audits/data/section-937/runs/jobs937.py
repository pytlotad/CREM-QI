# Audit 937: job list (no trailing spaces).  Program ../local937.cpp (local936 + PHB, print only).  Lines P of 923, 1S q 10.
# Order: P at H2 (Ps k 0.5 / 1 / 2, PHB 1, H 0.0025), W at H2 (hydrogen Z / F=0 / F=1 k 1), K (p-Ps q 10 k 1 at H, no PHB), P at H, W at H.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
q = lambda x: '_n1_L1_q10_' in x.split()[0]
P = [x for x in J923 if x.startswith('P_P_P_') and q(x)]
W = [x for x in J923 if (x.startswith('P_Q_H_Z_') or x.startswith('P_F_H_F0_') or x.startswith('P_F_H_F1_')) and q(x) and x.split()[0].endswith('_k10')]
L = [f"P2_{x} PHB=1 H=0.0025" for x in P]
L += [f"W2_{x} PHB=1 H=0.0025" for x in W]
L += ['K_' + x for x in P if x.split()[0] == 'P_P_P_pPs_n1_L1_q10_k10']
L += [f"P_{x} PHB=1" for x in P]
L += [f"W_{x} PHB=1" for x in W]
print('\n'.join(L))
