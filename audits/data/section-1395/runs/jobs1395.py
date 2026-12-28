# Audit 1395: 4 runs of local1395 = E_* lines of ../section-1357/runs/jobs1357.py + static field (RDP 1, EFA 0).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]
    if ch.startswith('H_'):
        assert line.endswith(' TEND=150000'); line = line[:-len('150000')] + '900000'; add = ' EFX=1e-5 EFA=0 EFT0=150000 EFT1=450000 RDP=1'
    else:
        assert line.endswith(' TEND=60000'); line = line[:-len('60000')] + '750000'; add = ' EFX=2.5e-6 EFA=0 EFT0=60000 EFT1=260000 RDP=1'
    J.append(f'F_{ch} ' + line + add)
assert len(J) == 4
for l in J: print(l)
