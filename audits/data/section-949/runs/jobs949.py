# Audit 949: job list (no trailing spaces).  Program ../section-947/local947.cpp with DARW 0 (= local923).
# Lines of 923: (1, 1/2) k 1 and (2, 1/2) k 4 at q 10 / 30 / 100, E0 = sqrt(1 - (L_s / n)^2) as 948.  T: long far starts q 100 TEND 2.4e5; Q: q 10 / 30; Z: KAPR=0.
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
def line(arm, ch, n, Ls, q, extra='', tend=None):
    nm = PRE[ch] + f"_n{n}_L1_q{q}_k{'10' if n == 1 else '40'}"; t = P[nm].split(); e = math.sqrt(1 - (Ls / n) ** 2)
    t = [f"E0={e:.10f}" if a.startswith('E0=') else a for a in t]
    if tend: t = [f"TEND={tend}" if a.startswith('TEND=') else a for a in t]
    t[0] = f"{arm}_{nm}_s{round(100 * Ls):03d}"; return ' '.join(t) + extra
L = [line('T', ch, 2, 1.0, 100, tend=240000) for ch in PRE] + [line('T', ch, 2, 1.7, 100, tend=240000) for ch in ('Z', 'F0', 'F1')]
ST = ((1, 0.4), (2, 0.7), (2, 1.3))
L += [line('Q', ch, n, Ls, q) for q in (30, 10) for n, Ls in ST for ch in PRE]
L += [line('Z', ch, n, Ls, 100, ' KAPR=0') for n, Ls in ST for ch in PRE]
print('\n'.join(L))
