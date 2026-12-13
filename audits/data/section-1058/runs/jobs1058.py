# Audit 1058: job list (no trailing spaces).  Program local1058.cpp (= local957 + DIRK).  Lines from jobs957.py:
# K unchanged (DIRK unset; cmp with 947 B); S with SOQ=1 -> DIRK=1 (cmp with 955 A without '# 1058' lines);
# H3 / H1 (hydrogen F0 / F1, j 3/2 / 1/2, q 10, k 0.5 / 1 / 2): SOQ=1 -> DARW=1 DSEL=1 DIRK=1.  o-Ps lines (P3 / P1) dropped (one-body rule).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L957 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-957', 'runs', 'jobs957.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
out = []
for x in L957:
    nm = x.split()[0]
    if nm.startswith('K_'): out.append(x)
    elif nm.startswith('S_'): out.append(x.replace(' SOQ=1', ' DIRK=1'))
    elif nm.startswith(('H3_', 'H1_')): out.append(x.replace(' SOQ=1', ' DARW=1 DSEL=1 DIRK=1'))
print('\n'.join(out))
