# Audit 951: job list (no trailing spaces).  Program local951.cpp (local947 + PSIP), DARW 0.
# D: KAPR 0, PSIP 1, TEND 3e4 (drift without chi); X: q 100 PSIP 1 off-target starts; G: L3 grid of 923 with PSIP 1 (hydrogen); K: 923 line PSIP 0.
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
def line(arm, ch, n, Ls, extra='', sub=None):
    nm = PRE[ch] + f"_n{n}_L1_q100_k{'10' if n == 1 else '40'}"; t = P[nm].split(); e = math.sqrt(1 - (Ls / n) ** 2)
    t = [f"E0={e:.10f}" if a.startswith('E0=') else a for a in t]
    for k, v in (sub or {}).items(): t = [f"{k}={v}" if a.startswith(k + '=') else a for a in t]
    t[0] = f"{arm}_{nm}_s{round(100 * Ls):03d}"; return ' '.join(t) + ' PSIP=1' + extra
L = [line('D', ch, n, Ls, ' KAPR=0', {'TEND': '30000'}) for n, Ls in ((1, 0.4), (1, 0.5), (2, 0.5), (2, 0.7), (2, 1.5)) for ch in PRE]
L += [line('X', ch, n, Ls) for n, Ls in ((1, 0.4), (2, 0.7), (2, 1.0), (2, 1.3)) for ch in PRE]
for ch in ('Z', 'F0', 'F1'):
    for n, ks in ((1, ('k05', 'k10', 'k20')), (2, ('k20', 'k40', 'k80'))):
        for q in (10, 30, 100):
            for k in ks: nm = f"{PRE[ch]}_n{n}_L1_q{q}_{k}"; L.append('G_' + P[nm] + ' PSIP=1')
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10']]
print('\n'.join(L))
