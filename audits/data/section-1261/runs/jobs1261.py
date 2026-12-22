# Audit 1261: track-1116 Ps (spinless) 1S / 2S with Darwin partner fields (DFLD 1, XRET 0), C 137, RCAN 1; base lines C1 / C2 of 1244.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
o = subprocess.run([sys.executable, '-B', os.path.join(B, 'section-1244', 'runs', 'jobs1244.py')], capture_output=True, text=True, check=True).stdout
L = {x.split()[0]: x for x in o.splitlines() if x.strip()}
for tag, base, k in (('D1k4', 'C1', '-4e-06'), ('D1k8', 'C1', '-8e-06'), ('D2k2', 'C2', '-2e-06'), ('D2k4', 'C2', '-4e-06')):
    s = L[base]; assert ' RCAN=1' in s and ' C=137 ' in s
    s = sub(s, ' KAPPA=-4e-06 ', f' KAPPA={k} '); s = sub(s, ' KAPR=-4e-06 ', f' KAPR={k} '); s = sub(s, ' XRET=1 ', ' XRET=0 ')
    print(tag + s[s.index(' '):] + ' DFLD=1')
