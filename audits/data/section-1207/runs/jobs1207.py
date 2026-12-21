# Audit 1207: Ps (ZP) line of 1204 (track 1116, spinless, local1159 unchanged) moved to the 1S Langer orbit (1, 1/2): N0 = 1, E0 = sqrt(3)/2
# (both entries), KAPPA = KAPR = -4e-6 (k4) / -8e-6 (k8), TEND 2e5.  Names S1_ZP_k4, S1_ZP_k8.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
l = [x for x in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1204', 'runs', 'jobs1204.py')], capture_output=True, text=True, check=True).stdout.splitlines() if x.startswith('ZP_k2 ')][0]
for a, b, c in ((' E0=0.968245836552 ', ' E0=0.866025403784 ', 2), (' N0=2.0 ', ' N0=1.0 ', 2), (' KAPPA=-2e-06 KAPR=-2e-06 ', ' KAPPA=-K KAPR=-K ', 1)):
    assert l.count(a) == c, a; l = l.replace(a, b)
for kn, kv in (('k4', '4e-06'), ('k8', '8e-06')): print(f'S1_ZP_{kn} ' + l.split(' ', 1)[1].replace('=-K', '=-' + kv))
