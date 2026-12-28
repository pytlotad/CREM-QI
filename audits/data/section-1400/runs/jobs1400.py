# Audit 1400: the 2 W90 Ps lines of ../section-1377/runs/jobs1377.py with TEND 2400000 -> 5200000 (local1325 unchanged).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1377', 'runs', 'jobs1377.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    assert l.endswith(' TEND=2400000'); J.append(l[:-len('2400000')] + '5200000')
assert len(J) == 2
for l in J: print(l)
