# Audit 1381: U0 scan of the Ps W60 run (start L/J 0.6, E0 0.8; reaches the Langer ellipse, 1369) -- local1325 unchanged, Ps lines of
# ../section-1357/runs/jobs1357.py with KAPPA = KAPR = -U0 and TEND = 1.2 / U0 (same U0 t = 1.2 as 1369 at 4e-6 Ha, TEND 3e5).
# U0 = 1e-6 / 2e-6 / 8e-6 / 1.6e-5 Ha; the 4e-6 point is the 1369 archive (same program and settings).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1357', 'runs', 'jobs1357.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1); ch = name[2:]
    if not ch.startswith('Ps'): continue
    assert line.count(' E0=0.8660254038 ') == 1 and line.endswith(' TEND=60000') and line.count(' KAPPA=-4e-06 KAPR=-4e-06 ') == 1
    for tag, u0 in (('U010', 1e-6), ('U020', 2e-6), ('U080', 8e-6), ('U160', 1.6e-5)):
        te = int(round(1.2 / u0)); l2 = line.replace(' E0=0.8660254038 ', ' E0=0.8 ').replace(' KAPPA=-4e-06 KAPR=-4e-06 ', f' KAPPA=-{u0:g} KAPR=-{u0:g} ')
        J.append((te, f'{tag}_{ch} ' + l2[:-len('60000')] + str(te)))
assert len(J) == 8
for _, l in sorted(J, key=lambda x: -x[0]): print(l)
