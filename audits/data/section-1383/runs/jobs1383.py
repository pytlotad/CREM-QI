# Audit 1383: channel difference d_o - d_p of Ps on the Langer ellipse versus C -- W60 runs (start L/J 0.6, E0 0.8) of local1325 (unchanged), Ps lines of
# ../section-1357/runs/jobs1357.py with E0 0.8 and TEND 300000 (= 1369 W60, U0 4e-6 Ha), only C changed: C = 194 and 274.  GAM and all else unchanged.
# The C = 137 point is the 1369 archive (same program and settings).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]
    if not ch.startswith('Ps'): continue
    assert line.count(' E0=0.8660254038 ') == 1 and line.endswith(' TEND=60000') and line.count(' C=137 ') == 1
    for cc in (274, 194):
        J.append(f'C{cc}_{ch} ' + line.replace(' E0=0.8660254038 ', ' E0=0.8 ').replace(' C=137 ', f' C={cc} ')[:-len('60000')] + '300000')
assert len(J) == 4
for l in J: print(l)
