# Audit 1210: lines ZX_k2 and ZH_k2 of 1204 (track 1116, spinless, (2, 1/2), local1159 unchanged) at step H/2 = 0.00125 (appended H= overrides
# the H=0.0025 of the line: env takes the last assignment).  Names H2_ZX_k2, H2_ZH_k2.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1204', 'runs', 'jobs1204.py')], capture_output=True, text=True, check=True).stdout.splitlines():
    if l.split()[0] in ('ZX_k2', 'ZH_k2'): assert l.count(' H=0.0025 ') == 1; print('H2_' + l + ' H=0.00125')
