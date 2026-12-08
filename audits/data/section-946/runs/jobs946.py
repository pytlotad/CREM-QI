# Audit 946: job list (no trailing spaces).  Program local946.cpp (= local923 + DARW).  Lines of 923 (step H) + DARW=1.
# D: hydrogen Z / F0 / F1, (1, 1/2) k 0.5 / 1 / 2 and (2, 1/2) k 2 / 4 / 8, q 10 / 30 / 100 (54); Ps p-Ps / o-Ps q 10 (12); K: Z 1S q 10 k 1 with DARW=0 (bytewise as 923).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = {x.split()[0]: x for x in J923}
KT = {1: ('k05', 'k10', 'k20'), 2: ('k20', 'k40', 'k80')}
L = [f"D_{P[f'{st}_n{n}_L1_q{q}_{kt}']} DARW=1" for n in (1, 2) for q in (10, 30, 100) for kt in KT[n] for st in ('P_Q_H_Z', 'P_F_H_F0', 'P_F_H_F1')]
L += [f"D_{P[f'P_P_P_{ch}_n{n}_L1_q10_{kt}']} DARW=1" for n in (1, 2) for kt in KT[n] for ch in ('pPs', 'oPs')]
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10'] + ' DARW=0']
print('\n'.join(L))
