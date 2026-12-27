# Audit 1377: 2 long Ps runs of local1325 (unchanged) = Ps lines of ../section-1357/runs/jobs1357.py with E0 0.4358898944 (W90, L/J 0.9) and TEND 2400000.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]
    if not ch.startswith('Ps'): continue
    assert line.count(' E0=0.8660254038 ') == 1 and line.endswith(' TEND=60000')
    for tag, e0 in (('W90', '0.4358898944'),):
        J.append(f'{tag}_{ch} ' + line.replace(' E0=0.8660254038 ', f' E0={e0} ')[:-len('60000')] + '2400000')
assert len(J) == 2
for l in J: print(l)
