# Audit 1338: capture start 0.95 of 1335 (L95, circular, local1325 unchanged) for hydrogen F = 0 and F = 1 at U0 5e-7 and 1e-6 Ha (1335: 2e-7).
# K: L95_H_F0 of 1335 (2e-7) to TEND 2e4 for comparison with the 1335 archive.  Usage: jobs1338.py B | K
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); st = sys.argv[1]
L = {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
if st == 'K': print('K_L95_H_F0' + L['L95_H_F0'][len('L95_H_F0'):].replace(' TEND=300000', ' TEND=20000'))
else:
    for ch in ('H_F0', 'H_F1'):
        l = L['L95_' + ch]; a = ' KAPPA=-2e-07 KAPR=-2e-07 '; assert l.count(a) == 1 and l.count(' TEND=300000') == 1
        for tag, k, te in (('u5', '5e-07', 150000), ('u10', '1e-06', 80000)):
            print(f'L95_{ch}_{tag}' + l[len('L95_' + ch):].replace(a, f' KAPPA=-{k} KAPR=-{k} ').replace(' TEND=300000', f' TEND={te}'))
