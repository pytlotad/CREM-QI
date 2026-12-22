# Audit 1250: C1 / C2 of 1244 (1S / 2S, RCAN 1, k4, C 137) without the self-reaction pair: LL=0 SRET=0 SAVG=0 (XRET 1 kept), local1244 unchanged.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
o = subprocess.run([sys.executable, '-B', os.path.join(B, 'section-1244', 'runs', 'jobs1244.py')], capture_output=True, text=True, check=True).stdout
for new, old in (('N1', 'C1'), ('N2', 'C2')):
    l = [x for x in o.splitlines() if x.startswith(old + ' ')][0]; assert l.count(' LL=1 SRET=1 SAVG=1 ') == 1 and ' XRET=1 ' in l and l.endswith(' RCAN=1')
    l = l.replace(' LL=1 SRET=1 SAVG=1 ', ' LL=0 SRET=0 SAVG=0 '); print(new + l[l.index(' '):])
