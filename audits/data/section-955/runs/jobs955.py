# Audit 955: job list (no trailing spaces).  Program local955.cpp (= local947 + HFC / SPS).  Lines of 923 (step H) + DARW=1 DSEL=1.
# A: hydrogen F0 / F1, (1, 1/2) k 0.5 / 1 / 2 and (2, 1/2) k 2 / 4 / 8, q 10 / 30 / 100, HFC=1 SPS=1 (36); Z: same F0 / F1 q 10, HFC=0 SPS=1 (12);
# P: Ps p-Ps / o-Ps q 10, HFC=1 SPS=1 (P1, 12) and HFC=0 SPS=1 (P0, 12); K: Z 1S q 10 k 1 without new switches and DARW (bytewise as 923).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
KT = {1: ('k05', 'k10', 'k20'), 2: ('k20', 'k40', 'k80')}; BASE = ' DARW=1 DSEL=1'
L = [f"A_{P[f'P_F_H_{ch}_n{n}_L1_q{q}_{kt}']}{BASE} HFC=1 SPS=1" for n in (1, 2) for q in (10, 30, 100) for kt in KT[n] for ch in ('F0', 'F1')]
L += [f"Z_{P[f'P_F_H_{ch}_n{n}_L1_q10_{kt}']}{BASE} SPS=1" for n in (1, 2) for kt in KT[n] for ch in ('F0', 'F1')]
L += [f"P{h}_{P[f'P_P_P_{ch}_n{n}_L1_q10_{kt}']}{BASE}{' HFC=1' if h else ''} SPS=1" for h in (1, 0) for n in (1, 2) for kt in KT[n] for ch in ('pPs', 'oPs')]
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10']]
print('\n'.join(L))
