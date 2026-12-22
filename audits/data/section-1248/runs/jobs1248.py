# Audit 1248: 2P (orbit (2, 3/2)) of track 1116 at C = 137 with RCAN=1 (canonical chi clock): P_ZP_k2 / P_ZP_k4 of 1205, local1244 unchanged.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def job(sec, name):
    o = subprocess.run([sys.executable, '-B', os.path.join(B, f'section-{sec}', 'runs', f'jobs{sec}.py')], capture_output=True, text=True, check=True).stdout
    l = [x for x in o.splitlines() if x.startswith(name + ' ')][0]; assert ' RCLK=1 ' in l and ' CANON=1 ' in l and ' C=137 ' in l; return l
for new, old in (('PCk2', 'P_ZP_k2'), ('PCk4', 'P_ZP_k4')): l = job(1205, old); print(new + l[l.index(' '):] + ' RCAN=1')
