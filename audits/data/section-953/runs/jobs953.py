# Audit 953: job list (no trailing spaces).  Program ../section-952/local952.cpp unchanged (local947 + capture stop; DARW 0).  L1 gate with radial seed.
# X: q 100 MODE 1 TEND 1.6e5, CAPF 4 (n 1) / 1.5 (n 2), CAPMIN 2e4; seed L_start = (n - 1/2) sqrt(1 - e^2) via E0 = sqrt(1 - (L_start / n)^2); K: 923 line.
import os, math, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
def sub(t, kv):
    for k, v in kv.items(): t = [f"{k}={v}" if a.startswith(k + '=') else a for a in t]
    return t
L = []
for n in (2, 1):
    for e in (0.0, 0.1, 0.3, 0.5, 0.7, 0.9):
        Ls = (n - 0.5) * math.sqrt(1 - e * e); E0 = math.sqrt(1 - (Ls / n) ** 2)
        for ch in PRE:
            nm = PRE[ch] + f"_n{n}_L1_q100_k{'10' if n == 1 else '40'}"; t = sub(P[nm].split(), {'E0': f"{E0:.10f}", 'TEND': '160000'})
            t[0] = f"X_{nm}_e{round(100 * e):03d}"; L.append(' '.join(t) + f" CAPF={'4' if n == 1 else '1.5'} CAPMIN=20000")
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10']]
print('\n'.join(L))
