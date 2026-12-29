# Audit 1405: 6 runs of local1404 (unchanged), hydrogen 1S only (R lines of ../section-1325/runs/jobs1325.py, F = 0 and F = 1, TEND 3e5).
# Only the psi guidance strength KAPPA is changed (KAPR, chi, stays -2e-7; chi guidance is power-free since 901).
#   A05_<ch>: KAPPA x5  (-1e-6), account on (SRET 0, SAVG 0, GBAL 1, LLACC 1) as in 1404
#   A20_<ch>: KAPPA x20 (-4e-6, the Ps value), account on
#   C20_<ch>: KAPPA x20, base switches (SRET 1, SAVG 1, GBAL 0) = control for the level shift from KAPPA alone
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1325', 'runs', 'jobs1325.py'),
                      'B', 'X'], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1)
    if name not in ('R_H_F0', 'R_H_F1'): continue
    ch = name[2:]
    assert line.count(' KAPPA=-2e-07 ') == 1 and line.count(' KAPR=-2e-07 ') == 1 and ' LL=1 ' in line and ' TEND=300000' in line
    for arm, kap, acc in (('A05', '-1e-06', 1), ('A20', '-4e-06', 1), ('C20', '-4e-06', 0)):
        x = line.replace(' KAPPA=-2e-07 ', ' KAPPA=' + kap + ' ')
        if acc:
            for a, b in ((' SRET=1 ', ' SRET=0 '), (' SAVG=1 ', ' SAVG=0 '), (' GBAL=0 ', ' GBAL=1 LLACC=1 ')):
                assert x.count(a) == 1, (a, ch); x = x.replace(a, b)
        J.append(arm + '_' + ch + ' ' + x)
assert len(J) == 6
for l in J: print(l)
