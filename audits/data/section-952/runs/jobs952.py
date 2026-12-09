# Audit 952: job list (no trailing spaces).  Program local952.cpp (local947 + capture stop CAPF / CAPMIN / CAPTOL; dynamics unchanged), DARW 0.  L1 gate literally.
# X: q 100 MODE 1 TEND 1.6e5 (upper bound), CAPF 4 (n 1) / 1.5 (n 2), CAPMIN 2e4, E0 = e 0 / 0.1 / 0.5 / 0.9, n 1 (k 1) and n 2 (k 4); B: MODE 0 q 100 TEND 1e4 on target, k series; K: 923 line.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
def sub(t, kv):
    for k, v in kv.items(): t = [f"{k}={v}" if a.startswith(k + '=') else a for a in t]
    return t
L = []
for n in (2, 1):
    for e in (0.0, 0.1, 0.5, 0.9):
        for ch in PRE:
            nm = PRE[ch] + f"_n{n}_L1_q100_k{'10' if n == 1 else '40'}"; t = sub(P[nm].split(), {'E0': f"{e:.10f}", 'TEND': '160000'})
            t[0] = f"X_{nm}_e{round(100 * e):03d}"; L.append(' '.join(t) + f" CAPF={'4' if n == 1 else '1.5'} CAPMIN=20000")
for ch in PRE:
    for n, Lt, ks in ((1, 'L1', ('k05', 'k10', 'k20')), (2, 'L1', ('k20', 'k40', 'k80')), (2, 'L3', ('k20', 'k40', 'k80'))):
        for k in ks:
            nm = PRE[ch] + f"_n{n}_L1_q100_{k}"; kv = {'TEND': '10000'}
            if Lt == 'L3': kv['E0'] = '0.6614378278'
            t = sub(P[nm].split(), kv); t[0] = f"B_{PRE[ch]}_n{n}_{Lt}_q100_{k}"; L.append(' '.join(t) + ' MODE=0')
L += ['K_' + P['P_Q_H_Z_n1_L1_q10_k10']]
print('\n'.join(L))
