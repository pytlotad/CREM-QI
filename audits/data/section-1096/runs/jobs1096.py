# Audit 1096: 2P lines A (2P1/2) and D (2P3/2) of ../../section-1094/runs/jobs1094.py with XROT 2, RCOR 0, AEPSI 2, JDIG 1.  G5: GAM 5e-4, k 0.5 / 1 (8 runs);
# G10: GAM 1e-3, KAPPA and KAPR x 4 (same 0.2 GAM^2 / mu convention), 2P1/2 k 0.5 / 1 and 2P3/2 k 0.5 (6 runs).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); out = []
for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1094', 'runs', 'jobs1094.py')], capture_output=True, text=True, check=True).stdout.splitlines():
    t = l.split()
    if t[0][0] not in 'AD': continue
    for pre, g, s in (('G5', '0.0005', 1), ('G10', '0.001', 4)):
        if pre == 'G10' and t[0][0] == 'D' and t[0].endswith('k10'): continue
        u = []
        for x in t[1:]:
            k, v = x.split('=')
            if k in ('RCOR', 'XROT'): continue
            if k in ('KAPPA', 'KAPR'): v = f'{float(v) * s:.12e}'
            if k == 'GAM': v = g
            u.append(f'{k}={v}')
        out.append(' '.join([f'{pre}_{t[0]}'] + u + ['RCOR=0', 'XROT=2', 'AEPSI=2', 'JDIG=1']))
assert len(out) == 14; print('\n'.join(sorted(out, key=lambda z: (z.startswith('G10'), z))))
