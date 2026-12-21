# Audit 1205: Ps (ZP) lines of 1204 (track 1116, spinless, local1159 unchanged) moved from the S orbit (2, 1/2) to the P orbit (2, 3/2):
# E0 = sqrt(7)/4 (both entries), KAPPA k2 / k4 as 1204, TEND 2e5.  Names P_ZP_k2, P_ZP_k4.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1204', 'runs', 'jobs1204.py')], capture_output=True, text=True, check=True).stdout.splitlines():
    if not l.startswith('ZP_'): continue
    assert l.count(' E0=0.968245836552 ') == 2; print('P_' + l.replace(' E0=0.968245836552 ', ' E0=0.661437827766 '))
