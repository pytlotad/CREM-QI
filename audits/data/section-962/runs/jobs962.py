# Audit 962: job list.  Program local962.cpp (= local955 + ANN).  Lines of 955 P1 (923 + DARW 1 DSEL 1 HFC 1 SPS 1, q 10) + ANN 1.
# N: o-Ps 1S k 0.5 / 1 / 2, 2S k 2 / 4 / 8.  K: p-Ps 1S k 1 (PT 0) -> bytewise as 955 P1 except the "# 962" line.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-955', 'runs', 'jobs955.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
KT = {1: ('k05', 'k10', 'k20'), 2: ('k20', 'k40', 'k80')}
L = ['N' + P[f'P1_P_P_P_oPs_n{n}_L1_q10_{kt}'][2:] + ' ANN=1' for n in (1, 2) for kt in KT[n]]
L += ['K' + P['P1_P_P_P_pPs_n1_L1_q10_k10'][2:] + ' ANN=1']
print('\n'.join(L))
