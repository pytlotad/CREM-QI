# Audit 943: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Lines of 923, q 10.
# P2: Ps CANON 0 at H2 (H 0.0025), 1S k 0.5 / 1 / 2, 2S k 2 / 4 / 8; HN: hydrogen Z / F0 / F1 CANON 0 at H; K (hydrogen Z 1S q 10 k 1, bytewise as 923).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = {x.split()[0]: x for x in J923}
KT = {1: ('k05', 'k10', 'k20'), 2: ('k20', 'k40', 'k80')}
L = [f"P2_{P[f'P_P_P_{ch}_n{n}_L1_q10_{kt}']} CANON=0 H=0.0025" for n in (1, 2) for kt in KT[n] for ch in ('pPs', 'oPs')]
L += [f"HN_{P[f'{st}_n{n}_L1_q10_{kt}']} CANON=0" for n in (1, 2) for kt in KT[n] for st in ('P_Q_H_Z', 'P_F_H_F0', 'P_F_H_F1')]
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10']]
print('\n'.join(L))
