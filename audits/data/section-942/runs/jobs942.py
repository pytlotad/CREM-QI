# Audit 942: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Lines P of 923, Ps 1S (k 0.5 / 1 / 2) and 2S (k 2 / 4 / 8), q 10, step H.
# Arms: ND (EFIX 0), NX (XRET 0), NL (LL 0 SRET 0 SAVG 0), NC (CANON 0); K (p-Ps 1S q 10 k 1, bytewise as 923).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = {x.split()[0]: x for x in J923}
KT = {1: ('k05', 'k10', 'k20'), 2: ('k20', 'k40', 'k80')}
SW = (('ND', 'EFIX=0'), ('NX', 'XRET=0'), ('NL', 'LL=0 SRET=0 SAVG=0'), ('NC', 'CANON=0'))
L = [f"{a}_{P[f'P_P_P_{ch}_n{n}_L1_q10_{kt}']} {s}" for a, s in SW for n in (1, 2) for kt in KT[n] for ch in ('pPs', 'oPs')]
L += ['K_' + P['P_P_P_pPs_n1_L1_q10_k10']]
print('\n'.join(L))
