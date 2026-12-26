# Audit 1369: 4 long Ps runs of local1325 (unchanged) = Ps lines of ../section-1357/runs/jobs1357.py with E0 (W60 0.8, W75 0.6614378278) and TEND 300000.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]
    if not ch.startswith('Ps'): continue
    assert line.count(' E0=0.8660254038 ') == 1 and line.endswith(' TEND=60000')
    for tag, e0 in (('W60', '0.8'), ('W75', '0.6614378278')):
        J.append(f'{tag}_{ch} ' + line.replace(' E0=0.8660254038 ', f' E0={e0} ')[:-len('60000')] + '300000')
assert len(J) == 4
for l in J: print(l)
