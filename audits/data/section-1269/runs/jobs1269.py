# Audit 1269: two extra KAPPA points (k1, k8) of spinless Ps 2P (orbit (2, 3/2)) with RCAN=1, C 137; base line PCk2 of 1248 (local1244 unchanged).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
o = subprocess.run([sys.executable, '-B', os.path.join(B, 'section-1248', 'runs', 'jobs1248.py')], capture_output=True, text=True, check=True).stdout
l = [x for x in o.splitlines() if x.startswith('PCk2 ')][0]
def sub(s, a, b): assert s.count(a) == 1, a; return s.replace(a, b)
for tag, k in (('PCk1', '-1e-06'), ('PCk8', '-8e-06')):
    s = sub(l, ' KAPPA=-2e-06 ', f' KAPPA={k} '); s = sub(s, ' KAPR=-2e-06 ', f' KAPR={k} '); print(tag + s[s.index(' '):])
