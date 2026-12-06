# Audit 926 arm F (definition of the psi clock on a free orbit): job list (no trailing spaces).  Program ../section-923/local923.cpp unchanged.
# 923 P lines 1S q 10 k 1 and 2S q 10 k 4 with KAPPA = 0, KAPR = 0 (no psi / chi forces, fields still written), TEND 20000; names F_<923 name>.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J923 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, **kv):
    t = x.split(); return ' '.join([f"{a.split('=')[0]}={kv[a.split('=')[0]]}" if '=' in a and a.split('=')[0] in kv else a for a in t])
L = ['F_' + sub(x, KAPPA='0', KAPR='0', TEND='20000') for x in J923 if x.startswith('P_') and (x.split()[0].endswith('_n1_L1_q10_k10') or x.split()[0].endswith('_n2_L1_q10_k40'))]
assert len(L) == 10, len(L)
print('\n'.join(L))
