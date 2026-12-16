# Audit 1094: hydrogen n 2 (lines of ../../section-1065/runs/jobs1065.py) with the 1092 / 1093 set: DX 0.2, GAM 5e-4, KAPPA and KAPR x 0.25, EAVG 1, CMD 1,
# TEND 120000.  A: 2P1/2 XROT 1 k 0.5 / 1;  B: 2P1/2 XROT 0 k 0.5;  C: 2P1/2 q 100 XROT 1 k 0.5;  D: 2P3/2 k 0.5 / 1 (circular, XROT without effect).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); L = {}
for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1065', 'runs', 'jobs1065.py')], capture_output=True, text=True, check=True).stdout.splitlines():
    if l.strip(): L[l.split()[0]] = l.split()[1:]
def mk(pre, src, xr, q=10):
    u = []
    for x in L[src]:
        k, v = x.split('=')
        if k == 'DX': v = '0.2000'
        if k == 'TEND': v = '120000'
        if k == 'KAPPA': v = f'{float(v) * .25:.12e}'
        if k == 'KAPR': v = f'{float(v) * .25 * q / 10:.12e}'
        u.append(f'{k}={v}')
    return ' '.join([pre + src[2:].replace('q10', f'q{q}')] + u + ['GAM=0.0005', 'EAVG=1', 'CMD=1', f'XROT={xr}'])
out = []
for ch in ('F0', 'F1'):
    for k in ('k05', 'k10'): out += [mk('A', f'H1_P_F_H_{ch}_n2_L2_q10_{k}', 1), mk('D', f'H3_P_F_H_{ch}_n2_L4_q10_{k}', 1)]
    out += [mk('B', f'H1_P_F_H_{ch}_n2_L2_q10_k05', 0), mk('C', f'H1_P_F_H_{ch}_n2_L2_q10_k05', 1, 100)]
assert len(out) == 12 and all('SPHI=1' in x for x in out); print('\n'.join(sorted(out)))
