# Audit 924 (source of y_psi = J_p - n in 1S): job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.
# K: 923 P lines of (1, 1/2) q 10 k 1, names K_<923 name>; arms on the 923 P lines of (1, 1/2) q 10 with parameters replaced:
# W16 (W x 0,8, DX = W / 5), W30 (W x 1,5, DX = W / 5), D (DX = W / 10, k 1 only), A (KAPR 0), C (C 274).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P1 = [x for x in J923 if x.startswith('P_') and '_n1_L1_q10_' in x.split()[0]]
def sub(x, **kv):
    t = x.split(); return ' '.join([f"{a.split('=')[0]}={kv[a.split('=')[0]]}" if '=' in a and a.split('=')[0] in kv else a for a in t])
def par(x, k): return float([a for a in x.split() if a.startswith(k + '=')][0].split('=')[1])
L = ['K_' + x for x in P1 if x.split()[0].endswith('_k10')]
for arm, f in (('W16', 0.8), ('W30', 1.5)):
    for x in P1:
        w = par(x, 'W') * f; L.append(arm + '_' + sub(x, W=f"{w}", DX=f"{w / 5:.4f}"))
for x in P1:
    if x.split()[0].endswith('_k10'): L.append('D_' + sub(x, DX=f"{par(x, 'W') / 10:.4f}"))
for x in P1: L.append('A_' + sub(x, KAPR=f"{0.0:.9e}"))
for x in P1: L.append('C_' + sub(x, C='274'))
print('\n'.join(L))
