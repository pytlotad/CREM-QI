# Audit 1099: 2P lines G5 of ../../section-1096/runs/jobs1096.py (XROT 2, RCOR 0, AEPSI 2, JDIG 1) at GAM 2.5e-4, KAPPA and KAPR x 1/4 (0.2 GAM^2 / mu convention), TEND 200000:
# 2P1/2 k 0.5 / 1 with H 0.0025 (4 runs), 2P3/2 k 0.5 with H 0.005 (circular, no growth of the atom's momentum; 2 runs).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); out = []
for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1096', 'runs', 'jobs1096.py')], capture_output=True, text=True, check=True).stdout.splitlines():
    t = l.split()
    if not t[0].startswith('G5_') or (t[0][3] == 'D' and t[0].endswith('k10')): continue
    u = ['G25_' + t[0][3:]]
    for x in t[1:]:
        k, v = x.split('=')
        if k in ('KAPPA', 'KAPR'): v = f'{float(v) / 4:.12e}'
        if k == 'GAM': v = '0.00025'
        if k == 'TEND': v = '200000'
        u.append(f'{k}={v}')
    out.append(' '.join(u + (['H=0.0025'] if t[0][3] == 'A' else [])))
assert len(out) == 6; print('\n'.join(sorted(out)))
