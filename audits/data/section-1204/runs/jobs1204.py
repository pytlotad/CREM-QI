# Audit 1204: track-1116 spinless lines of 1169 (local1159 unchanged, 1164 MP_F0 line, MS 0, SPHI 0, AEPSI 0) moved to the Langer S orbit
# (n 2, L 1/2): E0 = sqrt(15)/4 (both E0 entries of the line), at KAPPA = KAPR = -2e-6 (k2) and -4e-6 (k4); TEND 2e5.
# Pairs: ZH hydrogen (M1 1836.15267343), ZX M1 = 50, ZP positronium (M1 = 1); GAM ~ mu as 1169.  usage: jobs1204.py [TEND]
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); tend = sys.argv[1] if len(sys.argv) > 1 else '200000'
for name in ('ZH', 'ZX', 'ZP'):
    l = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1169', 'runs', 'jobs1169.py'), name, tend], capture_output=True, text=True, check=True).stdout.strip()
    for a, b in ((' E0=0.0000000000 ', ' E0=0.968245836552 '), (' E0=0.000000000000 ', ' E0=0.968245836552 '), (' KAPPA=-2e-07 KAPR=-2e-07 ', ' KAPPA=-K KAPR=-K ')):
        assert l.count(a) == 1, a; l = l.replace(a, b)
    for kn, kv in (('k2', '2e-06'), ('k4', '4e-06')): print(f'{name}_{kn} ' + l.split(' ', 1)[1].replace('=-K', '=-' + kv))
