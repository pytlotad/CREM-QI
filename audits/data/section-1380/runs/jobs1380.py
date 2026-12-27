# Audit 1380: 8 Ps runs of local1325 (unchanged) = Ps lines of ../section-1357/runs/jobs1357.py with E0 = sqrt(1 - x^2) for starts L/J x = 0.78 / 0.81 /
# 0.84 / 0.87 (between W75, which drifts to the Langer ellipse, 1369, and W90, which drifts to the circle, 1377) and TEND 600000.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]
    if not ch.startswith('Ps'): continue
    assert line.count(' E0=0.8660254038 ') == 1 and line.endswith(' TEND=60000')
    for tag, e0 in (('W78', '0.6257795139'), ('W81', '0.5864298765'), ('W84', '0.5425863987'), ('W87', '0.4930517214')):
        J.append(f'{tag}_{ch} ' + line.replace(' E0=0.8660254038 ', f' E0={e0} ')[:-len('60000')] + '600000')
assert len(J) == 8
for l in J: print(l)
