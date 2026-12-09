# Audit 950: job list (no trailing spaces).  Program ../section-947/local947.cpp with DARW 0 (= local923); all KAPR=0.
# Lines of 923 at q 100: (1, 1/2) k 1, (2, 1/2) k 4, E0 = sqrt(1 - (L_s / n)^2).  H2 / H4: H 0.0025 / 0.00125 TEND 3e4; P: KAPPA=0; M: map in L; K: 949 control.
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
def line(arm, ch, n, Ls, extra='', sub=None):
    nm = PRE[ch] + f"_n{n}_L1_q100_k{'10' if n == 1 else '40'}"; t = P[nm].split(); e = math.sqrt(1 - (Ls / n) ** 2)
    t = [f"E0={e:.10f}" if a.startswith('E0=') else a for a in t]
    for k, v in (sub or {}).items(): t = [f"{k}={v}" if a.startswith(k + '=') else a for a in t]
    t[0] = f"{arm}_{nm}_s{round(100 * Ls):03d}"; return ' '.join(t) + ' KAPR=0' + extra
L = []
for arm, h in (('H4', '0.00125'), ('H2', '0.0025')):
    L += [line(arm, ch, n, Ls, f" H={h}", {'TEND': '30000'}) for n, Ls in ((1, 0.4), (2, 0.7)) for ch in PRE]
L += [line('P', ch, n, Ls, ' KAPPA=0') for n, Ls in ((1, 0.4), (2, 0.7)) for ch in PRE]
L += [line('M', ch, n, Ls) for n, Ls in ((1, 0.5), (1, 0.6), (2, 0.5), (2, 1.0), (2, 1.5), (2, 1.7)) for ch in PRE]
L += [line('K', 'Z', 1, 0.4)]
print('\n'.join(L))
