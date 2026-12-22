# Audit 1256: third (k2) and control (k16) KAPPA point of track-1116 1S at C 137 with RCAN=1; local1244 unchanged; base line S1_ZP_k4 of 1207.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
o = subprocess.run([sys.executable, '-B', os.path.join(B, 'section-1207', 'runs', 'jobs1207.py')], capture_output=True, text=True, check=True).stdout
l = [x for x in o.splitlines() if x.startswith('S1_ZP_k4 ')][0]; assert ' RCLK=1 ' in l and ' CANON=1 ' in l and ' C=137 ' in l
for tag, k in (('C1k2', '-2e-06'), ('C1k16', '-1.6e-05')):
    s = sub(l, ' KAPPA=-4e-06 ', f' KAPPA={k} '); s = sub(s, ' KAPR=-4e-06 ', f' KAPR={k} '); print(tag + s[s.index(' '):] + ' RCAN=1')
