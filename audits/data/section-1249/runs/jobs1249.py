# Audit 1249: B1_k4 of 1217 (Ps 1S, Darwin contact only: G1 = g_e, DARW 1 DSEL 1, C 137) with RCAN=1 (canonical chi clock), local1249.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
o = subprocess.run([sys.executable, '-B', os.path.join(B, 'section-1217', 'runs', 'jobs1217.py')], capture_output=True, text=True, check=True).stdout
l = [x for x in o.splitlines() if x.startswith('B1_k4 ')][0]; assert ' RCLK=1 ' in l and ' CANON=1 ' in l and ' C=137 ' in l and ' DARW=1 ' in l
print('BC' + l[l.index(' '):] + ' RCAN=1')
