# Audit 1236: spinless Ps references of track 1116 on the n = 2 orbits at C = 274 (everything else as at C = 137):
# S274 = ZP_k4 of 1204 (orbit (2, 1/2)), P274 = P_ZP_k4 of 1205 (orbit (2, 3/2)), local1159 unchanged (as the references).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..', '..')
def job(sec, name):
    o = subprocess.run([sys.executable, '-B', os.path.join(B, f'section-{sec}', 'runs', f'jobs{sec}.py')], capture_output=True, text=True, check=True).stdout
    l = [x for x in o.splitlines() if x.startswith(name + ' ')][0]; assert l.count(' C=137 ') == 1; return l.replace(' C=137 ', ' C=274 ')
for new, sec, old in (('S274k4', 1204, 'ZP_k4'), ('P274k4', 1205, 'P_ZP_k4')): l = job(sec, old); print(new + l[l.index(' '):])
