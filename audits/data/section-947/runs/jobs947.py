# Audit 947: job list (no trailing spaces).  Program local947.cpp (= local946 + DSEL / LTH).
# (2, 3/2) lines = 923 (1, 1/2) lines of the same channel / q / k with N0=2.00 E0=0.6614378278 (as 910).  B: DARW 0; S: DARW 1 DSEL 1; N: DARW 1 DSEL 0
# (hydrogen Z / F0 / F1, q 10, k 0.5 / 1 / 2).  P0 / P1: Ps (2, 3/2) q 10 k 1 DARW 0 / DARW 1 DSEL 1.  T: 946 D lines of S states + DSEL=1.  K: 923 K-free line + DSEL=1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
job = lambda sec: [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, sec, 'runs', f"jobs{sec[-3:]}.py")], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P923 = {x.split()[0]: x for x in job('section-923')}; P946 = {x.split()[0]: x for x in job('section-946')}
def l32(nm):
    t = P923[nm].split(); t[0] = t[0].replace('_n1_L1_', '_n2_L3_')
    t = ['N0=2.00' if a.startswith('N0=') else 'E0=0.6614378278' if a.startswith('E0=') else a for a in t]; return ' '.join(t)
HS = ('P_Q_H_Z', 'P_F_H_F0', 'P_F_H_F1'); KT = ('k05', 'k10', 'k20')
L = []
for arm, extra in (('B', ''), ('S', ' DARW=1 DSEL=1'), ('N', ' DARW=1 DSEL=0')):
    L += [f"{arm}_{l32(f'{st}_n1_L1_q10_{kt}')}{extra}" for kt in KT for st in HS]
for arm, extra in (('P0', ''), ('P1', ' DARW=1 DSEL=1')):
    L += [f"{arm}_{l32(f'P_P_P_{ch}_n1_L1_q10_k10')}{extra}" for ch in ('pPs', 'oPs')]
T = [f'D_{st}_n1_L1_q10_k10' for st in HS] + [f'D_{st}_n2_L1_q10_k40' for st in HS] + [f'D_P_P_P_{ch}_n1_L1_q10_k10' for ch in ('pPs', 'oPs')]
L += ['T_' + P946[nm][2:] + ' DSEL=1' for nm in T]
L += ['K_' + P923['P_Q_H_Z_n1_L1_q10_k10'] + ' DSEL=1']
print('\n'.join(L))
