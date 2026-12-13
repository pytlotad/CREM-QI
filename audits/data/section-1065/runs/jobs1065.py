# Audit 1065: job list (no trailing spaces).  Program local1065.cpp (= local1058 + SPHI).  From jobs1058.py:
# K unchanged (SPHI unset; cmp with 947 B).  H3 (j 3/2): E0 0 (L 2), H1 (j 1/2): E0 0.8660254038 (L 1); DARW=1 DSEL=1 DIRK=1 -> SPHI=1.
# C3 / C1: the same starts, k 1 only, without SPHI (control).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L58 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1058', 'runs', 'jobs1058.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
E0 = {'H3': ('0.0', 'L4'), 'H1': ('0.8660254038', 'L2')}
out = []
for x in L58:
    nm = x.split()[0]; ar = nm.split('_')[0]
    if ar == 'K': out.append(x); continue
    if ar not in E0: continue
    e0, lt = E0[ar]; y = x.replace(' E0=0.6614378278 ', f' E0={e0} ').replace('_L3_', f'_{lt}_')
    assert ' DARW=1 DSEL=1 DIRK=1' in y; out.append(y.replace(' DARW=1 DSEL=1 DIRK=1', ' SPHI=1'))
    if nm.endswith('_k10'): out.append(('C' + ar[1:] + y[2:]).replace(' DARW=1 DSEL=1 DIRK=1', ''))
print('\n'.join(out))
