# Audit 927 (source of J_tot - Jr - L = -0,13 p on the free 1S orbit; spin phase): job list (no trailing spaces).  Program ../section-923/local923.cpp
# unchanged.  Lines of arm F of 926 (KAPPA = KAPR = 0, TEND 20000).  K: 1S Z and 2S Z unchanged (K_<926 name>); NX XRET 0, NL LL 0, NB XRET 0 LL 0,
# NC CANON 0.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
J926 = [' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-926', 'runs', 'jobs926.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
assert len(J926) == 10
def sub(x, **kv):
    t = x.split(); r = ' '.join([f"{a.split('=')[0]}={kv[a.split('=')[0]]}" if '=' in a and a.split('=')[0] in kv else a for a in t])
    for k in kv: assert f' {k}=' in ' ' + x, k
    return r
L = ['K_' + x for x in J926 if x.split()[0] in ('F_P_Q_H_Z_n1_L1_q10_k10', 'F_P_Q_H_Z_n2_L1_q10_k40')]
for arm, kv in (('NX', dict(XRET='0')), ('NL', dict(LL='0')), ('NB', dict(XRET='0', LL='0')), ('NC', dict(CANON='0'))):
    for x in J926: L.append(arm + '_' + sub(x, **kv))
print('\n'.join(L))
