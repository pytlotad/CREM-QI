# Audit 932: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Ps lines P of 923, 1S q 10 (k 0.5 / 1 / 2).
# Order: H2 runs of NR / NC / NP (H 0.0025), K (p-Ps q 10 k 1 at H), H runs of NR / NC / NP.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = [x for x in J923 if x.startswith('P_P_P_') and '_n1_L1_q10_' in x.split()[0]]
SW = (('NR', 'RCOR=0'), ('NC', 'CHIR=0'), ('NP', 'PCOR=0 RCOR=0'))
L = [f"{a}2_{x} {s} H=0.0025" for a, s in SW for x in P]
L += ['K_' + x for x in P if x.split()[0] == 'P_P_P_pPs_n1_L1_q10_k10']
L += [f"{a}_{x} {s}" for a, s in SW for x in P]
print('\n'.join(L))
