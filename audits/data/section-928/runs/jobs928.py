# Audit 928 (-0,13 p in the free 1S reading: L variation or numerics): job list (no trailing spaces).  Program local928.cpp (local923 + LTH print).
# Lines of arm F of 926 (KAPPA = KAPR = 0, TEND 20000).  K: LTH 0, 1S Z and 2S Z (K_<926 name>); P: LTH 1; H2: LTH 1 H 0.0025; H4: LTH 1 H 0.00125 (1S).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J926 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-926', 'runs', 'jobs926.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
assert len(J926) == 10 and all(' H=' not in x and ' LTH=' not in x for x in J926)
L = ['K_' + x for x in J926 if x.split()[0] in ('F_P_Q_H_Z_n1_L1_q10_k10', 'F_P_Q_H_Z_n2_L1_q10_k40')]
L += ['P_' + x + ' LTH=1' for x in J926]
L += ['H2_' + x + ' LTH=1 H=0.0025' for x in J926]
L += ['H4_' + x + ' LTH=1 H=0.00125' for x in J926 if '_n1_' in x.split()[0]]
print('\n'.join(L))
