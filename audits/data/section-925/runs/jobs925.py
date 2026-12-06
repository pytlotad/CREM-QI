# Audit 925 (field memory GAM vs y_psi = J_p - n in 1S): job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.
# K: 923 P lines of (1, 1/2) q 10 k 1, names K_<923 name>; arms on the 923 P lines of (1, 1/2) q 10: G05 (GAM 5e-4, KAPPA and KAPR x 0,5),
# G20 (GAM 2e-3, KAPPA and KAPR x 2).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
P1 = [x for x in J923 if x.startswith('P_') and '_n1_L1_q10_' in x.split()[0]]
def sub(x, **kv):
    t = x.split(); return ' '.join([f"{a.split('=')[0]}={kv[a.split('=')[0]]}" if '=' in a and a.split('=')[0] in kv else a for a in t])
def par(x, k): return float([a for a in x.split() if a.startswith(k + '=')][0].split('=')[1])
L = ['K_' + x for x in P1 if x.split()[0].endswith('_k10')]
for arm, g, f in (('G05', '5e-4', 0.5), ('G20', '2e-3', 2.0)):
    for x in P1:
        assert 'GAM=' not in x
        L.append(arm + '_' + sub(x, KAPPA=f"{par(x, 'KAPPA') * f:.9e}", KAPR=f"{par(x, 'KAPR') * f:.9e}") + f" GAM={g}")
print('\n'.join(L))
