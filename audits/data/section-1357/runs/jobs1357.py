# Audit 1357: capture 0.95 -> 1 onto the Langer 1S torus (L = 1/2, J_r = 1/2 at J = 1) in track 1116, local1325 unchanged, empty field.  Start: N0 0.95,
# E0 = sqrt(3)/2 (L_start = 0.95 x 1/2 = 0.475, J_r 0.475).  Settings = L95 lines of ../section-1335/runs/jobs1335.py: Ps (o / p) at U0 4e-6 Ha,
# TEND 60000; hydrogen control (F = 0 / F = 1, SPHI 1, AEPSI 2) at U0 1e-6 Ha (KAPPA = KAPR = -1e-06), TEND 150000.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    if not l.startswith('L95_'): continue
    name, line = l.split(' ', 1); ch = name[4:]; assert line.count('E0=0 ') == 1 and line.count('TEND=300000') == 1
    if ch.startswith('H_'):
        a = ' KAPPA=-2e-07 KAPR=-2e-07 '; assert line.count(a) == 1; line = line.replace(a, ' KAPPA=-1e-06 KAPR=-1e-06 '); te = 150000
    else: te = 60000
    J.append((te, f'E_{ch} ' + line.replace('E0=0 ', 'E0=0.8660254038 ').replace('TEND=300000', f'TEND={te}')))
assert len(J) == 4
for _, l in sorted(J, key=lambda x: -x[0]): print(l)
