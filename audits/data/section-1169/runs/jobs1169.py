# Audit 1169: track-1116 circular 2P-type torus (n 2, L 2; 1164 MP_F0 line) WITHOUT SPIN (MS1 = MS2 = 0, SPHI 0, AEPSI 0) for three pairs:
# ZH hydrogen (M1 1836.15267343), ZX fictitious M1 = 50, ZP positronium (M1 = 1); GAM ~ mu (rule 1164); W, DX from WAUTO.
# usage: jobs1169.py NAME(ZH|ZX|ZP) TEND
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); name, tend = sys.argv[1], sys.argv[2]
M1 = {'ZH': 1836.15267343, 'ZX': 50.0, 'ZP': 1.0}[name]; GAM = 7.559e-9 * (M1 / (M1 + 1)) / (1836.15267343 / 1837.15267343)
L = [l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1164', 'runs', 'jobs1164.py')], capture_output=True, text=True, check=True).stdout.splitlines() if l.split()[0] == 'MP_F0']
assert len(L) == 1; l = L[0]
for a, b in ((' M1=206.768282702 ', ' M1=%.9f ' % M1), (' GAM=7.526715e-09 ', ' GAM=%.6e ' % GAM), (' SPHI=1 ', ' SPHI=0 '), (' AEPSI=2 ', ' AEPSI=0 '), (' MS1=-0.5 MS2=0.5 ', ' MS1=0 MS2=0 ')):
    assert l.count(a) == 1, a; l = l.replace(a, b)
print(name + ' ' + l.split(' ', 1)[1] + ' TEND=%s' % tend)
