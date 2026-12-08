# Audit 936: job list (no trailing spaces).  Program ../local936.cpp (local935 + PEVT).  Lines P of 923, 1S q 10 (k 0.5 / 1 / 2).
# Order: P at H2 (Ps, PEVT 1 MAST 1, H 0.0025), K (p-Ps q 10 k 1 at H, no PEVT / MAST), C (PEVT 1 only, k 1, Ps and hydrogen at H), P at H (Ps),
# W (hydrogen Z / F=0 / F=1, PEVT 1 MAST 1, at H).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
q = lambda x: '_n1_L1_q10_' in x.split()[0]
P = [x for x in J923 if x.startswith('P_P_P_') and q(x)]
W = [x for x in J923 if (x.startswith('P_Q_H_Z_') or x.startswith('P_F_H_F0_') or x.startswith('P_F_H_F1_')) and q(x)]
L = [f"P2_{x} PEVT=1 MAST=1 H=0.0025" for x in P]
L += ['K_' + x for x in P if x.split()[0] == 'P_P_P_pPs_n1_L1_q10_k10']
L += [f"C_{x} PEVT=1" for x in P + W if x.split()[0].endswith('_k10')]
L += [f"P_{x} PEVT=1 MAST=1" for x in P]
L += [f"W_{x} PEVT=1 MAST=1" for x in W]
print('\n'.join(L))
