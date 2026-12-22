# Audit 1245: the second KAPPA point of track 1116 at C = 137 with RCAN=1 (canonical chi clock), local1244 unchanged:
# 1S: S1_ZP_k8 of 1207 (pair k4 / k8 as 1207), 2S: ZP_k2 of 1204 (pair k2 / k4 as 1204 / 1236).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def job(sec, name):
    o = subprocess.run([sys.executable, '-B', os.path.join(B, f'section-{sec}', 'runs', f'jobs{sec}.py')], capture_output=True, text=True, check=True).stdout
    l = [x for x in o.splitlines() if x.startswith(name + ' ')][0]; assert ' RCLK=1 ' in l and ' CANON=1 ' in l and ' C=137 ' in l; return l
for new, sec, old in (('C1k8', 1207, 'S1_ZP_k8'), ('C2k2', 1204, 'ZP_k2')): l = job(sec, old); print(new + l[l.index(' '):] + ' RCAN=1')
