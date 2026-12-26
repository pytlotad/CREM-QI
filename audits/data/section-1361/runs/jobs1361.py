# Audit 1361: 12 runs of local1325 (unchanged) = lines of ../section-1357/runs/jobs1357.py with E0 changed: L/J = sqrt(1 - E0^2) = 0.6 / 0.75 / 0.9.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]; assert line.count(' E0=0.8660254038 ') == 1
    te = int(line.split('TEND=')[1])
    for tag, e0 in (('W60', '0.8'), ('W75', '0.6614378278'), ('W90', '0.4358898944')):
        J.append((te, f'{tag}_{ch} ' + line.replace(' E0=0.8660254038 ', f' E0={e0} ')))
assert len(J) == 12
for _, l in sorted(J, key=lambda x: -x[0]): print(l)
