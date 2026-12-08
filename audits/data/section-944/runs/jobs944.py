# Audit 944: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Hydrogen lines of 923 (Z / F0 / F1), q 10.
# Base (CANON 1) missing: 1S H4 k 0.5 / 2 (B4_), 2S H2 (B2_), 2S H4 (B4_); CANON 0: H2 (N2_), H4 (N4_); K: Z 1S q 10 k 1 at H4 (bytewise as 929 H4_).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P = {x.split()[0]: x for x in J923}
KT = {1: ('k05', 'k10', 'k20'), 2: ('k20', 'k40', 'k80')}; ST = ('P_Q_H_Z', 'P_F_H_F0', 'P_F_H_F1'); HS = {'2': 'H=0.0025', '4': 'H=0.00125'}
L = []
for n in (1, 2):
    for s in ('2', '4'):
        for kt in KT[n]:
            for st in ST:
                x = P[f'{st}_n{n}_L1_q10_{kt}']
                if not (n == 1 and (s == '2' or kt == 'k10')): L.append(f"B{s}_{x} {HS[s]}")
                L.append(f"N{s}_{x} CANON=0 {HS[s]}")
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10'] + ' H=0.00125']
print('\n'.join(L))
