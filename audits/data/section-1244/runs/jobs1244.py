# Audit 1244: the k4 references of track 1116 at C = 137 (1S: S1_ZP_k4 of 1207, 2S: ZP_k4 of 1204) with RCAN=1 (canonical chi clock), local1244.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def job(sec, name):
    o = subprocess.run([sys.executable, '-B', os.path.join(B, f'section-{sec}', 'runs', f'jobs{sec}.py')], capture_output=True, text=True, check=True).stdout
    l = [x for x in o.splitlines() if x.startswith(name + ' ')][0]; assert ' RCLK=1 ' in l and ' CANON=1 ' in l and ' C=137 ' in l; return l
for new, sec, old in (('C1', 1207, 'S1_ZP_k4'), ('C2', 1204, 'ZP_k4')): l = job(sec, old); print(new + l[l.index(' '):] + ' RCAN=1')
