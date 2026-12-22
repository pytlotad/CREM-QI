# Audit 1246: 1S of track 1116 at C = 274 with RCAN=1 (canonical chi clock), KAPPA 4e-6 and 8e-6 (S1_ZP_k4 / S1_ZP_k8 of 1207 with C=274), local1244 unchanged.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def job(sec, name):
    o = subprocess.run([sys.executable, '-B', os.path.join(B, f'section-{sec}', 'runs', f'jobs{sec}.py')], capture_output=True, text=True, check=True).stdout
    l = [x for x in o.splitlines() if x.startswith(name + ' ')][0]; assert ' RCLK=1 ' in l and ' CANON=1 ' in l and l.count(' C=137 ') == 1; return l.replace(' C=137 ', ' C=274 ')
for new, old in (('K4C274', 'S1_ZP_k4'), ('K8C274', 'S1_ZP_k8')): l = job(1207, old); print(new + l[l.index(' '):] + ' RCAN=1')
