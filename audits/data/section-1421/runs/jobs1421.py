# Audit 1421: hydrogen F = 0 / F = 1 on the Langer 1S ellipse (E0 0.866, BOXF 18) at q = 0.70 (KAPPA = KAPR = -7.995645e-6),
# from the R_H lines of ../section-1325/runs/jobs1325.py B.  P: local1419 RR 2 RRP 1 (return off); R: local1325 base line;
# K: local1419 RR 1 RRP 1 TEND 1000 (return off).  Format: name binary env...
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1325', 'runs', 'jobs1325.py'),
                      'B', 'X'], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1)
    if name not in ('R_H_F0', 'R_H_F1'): continue
    ch = name[2:]
    for a, b in ((' E0=0 ', ' E0=0.866025403784 '), (' BOXF=8 ', ' BOXF=18 '), (' KAPPA=-2e-07 ', ' KAPPA=-7.995645e-06 '), (' KAPR=-2e-07 ', ' KAPR=-7.995645e-06 ')):
        assert line.count(a) == 1, (a, ch); line = line.replace(a, b)
    assert line.endswith(' TEND=300000')
    base = line
    off = line
    for a, b in ((' LL=1 ', ' LL=0 '), (' SRET=1 ', ' SRET=0 '), (' SAVG=1 ', ' SAVG=0 '), (' RR=0 ', ' RR=@ ')):
        assert off.count(a) == 1, (a, ch); off = off.replace(a, b)
    J.append(f'P_{ch} local1419 ' + off.replace(' RR=@ ', ' RR=2 ') + ' RRP=1')
    J.append(f'R_{ch} local1325c ' + base)
    J.append(f'K_{ch} local1419 ' + off[:-len('300000')].replace(' RR=@ ', ' RR=1 ') + '1000 RRP=1')
assert len(J) == 6
J.sort(key=lambda s: ('P_' not in s.split()[0], 'R_' not in s.split()[0]))
for l in J: print(l)
