# Audit 939: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Lines P of 923, 1S q 10.
# Order: H8 (p-Ps / o-Ps, H 0.000625) k 1, k 0.5, k 2; K (p-Ps q 10 k 1 at H).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = {x.split()[0]: x for x in J923 if x.startswith('P_P_P_') and '_n1_L1_q10_' in x.split()[0]}
L = [f"H8_{P[f'P_P_P_{ch}_n1_L1_q10_{kt}']} H=0.000625" for kt in ('k10', 'k05', 'k20') for ch in ('pPs', 'oPs')]
L += ['K_' + P['P_P_P_pPs_n1_L1_q10_k10']]
print('\n'.join(L))
