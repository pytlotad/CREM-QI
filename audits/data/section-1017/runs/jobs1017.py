# Audit 1017: job list.  Lines of 953 (../section-953/runs/jobs953.py) unchanged except name, MAS, SLIP, TEND.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
X = {x.split()[0]: x.split() for x in subprocess.run([sys.executable, os.path.join(A, 'section-953', 'runs', 'jobs953.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
PRE = ('P_Q_H_Z', 'P_F_H_F0', 'P_F_H_F1', 'P_P_P_pPs', 'P_P_P_oPs')
ST = (('n1', '10', 'e030'), ('n2', '40', 'e030'), ('n2', '40', 'e090'))
def sub(t, kv):
    t = list(t)
    for k, v in kv.items():
        if any(a.startswith(k + '=') for a in t[1:]): t = [t[0]] + [f"{k}={v}" if a.startswith(k + '=') else a for a in t[1:]]
        else: t.append(f"{k}={v}")
    return t
L = []
src = X['X_P_Q_H_Z_n1_L1_q100_k10_e030']; t = list(src); t[0] = 'K_' + src[0]; L.append(' '.join(t))
for arm, kv in (('A0', {'MAS': '0', 'TEND': '40000'}), ('A2', {'MAS': '2', 'SLIP': '3.14159265358979', 'TEND': '40000'}), ('AS', {'MAS': '2', 'SLIP': '3.1026', 'TEND': '40000'})):
    for n, k, e in ST:
        for p in PRE:
            src = X[f"X_{p}_{n}_L1_q100_k{k}_{e}"]; t = sub(src, kv); t[0] = arm + '_' + src[0]; L.append(' '.join(t))
print('\n'.join(L))
