# Audit 931: job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.  Lines F of 926 for Ps 1S (KAPPA = KAPR = 0).
# K: F_P_P_P_pPs_n1_L1_q10_k10 at H; X: NX (XRET 0), NL (LL 0 SRET 0 SAVG 0), NB (both), NC (CANON 0) at H and H2 (p-Ps, o-Ps).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J926 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-926', 'runs', 'jobs926.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
F = [x for x in J926 if x.split()[0] in ('F_P_P_P_pPs_n1_L1_q10_k10', 'F_P_P_P_oPs_n1_L1_q10_k10')]
SW = (('NX', 'XRET=0'), ('NL', 'LL=0 SRET=0 SAVG=0'), ('NB', 'XRET=0 LL=0 SRET=0 SAVG=0'), ('NC', 'CANON=0'))
L = ['K_' + x for x in F if x.startswith('F_P_P_P_pPs')]
for st, h in (('H', ''), ('H2', ' H=0.0025')):
    for a, s in SW: L += [f"{a}{'' if st == 'H' else '2'}_{x} {s}{h}" for x in F]
print('\n'.join(L))
