# Audit 1092: job list = 8 lines (k 0.5, 1) of ../../section-1087/runs/jobs1087.py with DX 0.2, GAM 5e-4, KAPPA and KAPR x 0.25.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); out = []
for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1087', 'runs', 'jobs1087.py')], capture_output=True, text=True, check=True).stdout.splitlines():
    t = l.split()
    if not t or t[0].endswith('k20'): continue
    u = [t[0]]
    for x in t[1:]:
        k, v = x.split('=')
        if k == 'DX': v = '0.2000'
        if k in ('KAPPA', 'KAPR'): v = f'{float(v) * .25:.12e}'
        u.append(f'{k}={v}')
    out.append(' '.join(u + ['GAM=0.0005']))
assert len(out) == 8; print('\n'.join(sorted(out, key=lambda s: ('_k05' not in s, 'H5' in s))))
