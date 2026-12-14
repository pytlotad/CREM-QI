# Audit 1077: job list (no trailing spaces).  Program ../section-1065/local1065.cpp (SPHI unset).  7 lines of ../section-1076/runs/jobs1076.py
# in three variants: A LL=0, B XRET=0, C SAVG=0; names {A,B,C}_n{n}_L{2L}.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L76 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1076', 'runs', 'jobs1076.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
VAR = {'A': ('LL', 'LL=0'), 'B': ('XRET', 'XRET=0'), 'C': ('SAVG', 'SAVG=0')}
out = []
for v, (k, s) in VAR.items():
    for x in L76:
        t = x.split(); assert t[0].startswith('F_') and sum(a.split('=')[0] == k for a in t[1:]) == 1
        out.append(' '.join([v + t[0][1:]] + [s if a.split('=')[0] == k else a for a in t[1:]]))
print('\n'.join(out))
