# Audit 948: job list (no trailing spaces).  Program ../section-947/local947.cpp with DARW 0 (= local923).
# Lines of 923 at q 100: (1, 1/2) k 1 and (2, 1/2) k 4, E0 = sqrt(1 - (L_s / n)^2).  X: off-target starts, 5 channels; Z: KAPR=0 controls; C: on-target n 2 L 3/2; K: 923 Z 1S q 10 k 1.
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
base = {1: '_n1_L1_q100_k10', 2: '_n2_L1_q100_k40'}
def line(arm, ch, n, Ls, extra=''):
    nm = PRE[ch] + base[n]; t = P[nm].split(); e = math.sqrt(1 - (Ls / n) ** 2)
    t = [f"E0={e:.10f}" if a.startswith('E0=') else a for a in t]; t[0] = f"{arm}_{nm}_s{round(100 * Ls):03d}"; return ' '.join(t) + extra
S = {1: (0.4, 0.6), 2: (0.7, 1.0, 1.3, 1.7)}
L = [line('X', ch, n, Ls) for n in (2, 1) for Ls in S[n] for ch in PRE]
L += [line('Z', 'Z', 1, 0.4, ' KAPR=0'), line('Z', 'Z', 2, 0.7, ' KAPR=0'), line('Z', 'Z', 2, 1.3, ' KAPR=0'), line('Z', 'oPs', 2, 1.3, ' KAPR=0')]
L += [line('C', 'Z', 2, 1.5)]
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10']]
print('\n'.join(L))
