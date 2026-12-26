# Audit 1337: p-Ps at a second U0.  (A) local1215 (unchanged): B1 and P1 of 1217 at KAPPA -8e-6 (k8), so that C(p) = P1 - B1 and the 1S hyperfine
# O1_k8 - P1_k8 exist at two U0 (1217 had P1 only at k4).  (B) local1325 (unchanged): capture start 0.95 of 1335 (L95, circular) for o-Ps and p-Ps
# at U0 2e-6 and 8e-6 Ha (1335: 4e-6).  K1: L95_Ps_p of 1335 (4e-6) to TEND 2e4 for comparison with the 1335 archive.
# Usage: jobs1337.py A | B | K
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); st = sys.argv[1]
def run(p): return subprocess.run([sys.executable, '-B', p], capture_output=True, text=True, check=True).stdout.splitlines()
if st == 'A':
    L = {l.split()[0]: l for l in run(os.path.join(D, '..', '..', 'section-1217', 'runs', 'jobs1217.py'))}
    for name, src in (('B1_k8', 'B1_k4'), ('P1_k8', 'P1_k4')):
        l = L[src]; a, b = ' KAPPA=-4e-06 KAPR=-4e-06 ', ' KAPPA=-8e-06 KAPR=-8e-06 '
        assert l.count(a) == 1, (src, l); print(name + l[l.index(' '):].replace(a, b))
else:
    L = {l.split()[0]: l for l in run(os.path.join(D, '..', '..', 'section-1335', 'runs', 'jobs1335.py'))}
    if st == 'K': print('K_L95_Ps_p' + L['L95_Ps_p'][len('L95_Ps_p'):].replace(' TEND=300000', ' TEND=20000'))
    else:
        for ch in ('Ps_o', 'Ps_p'):
            l = L['L95_' + ch]; a = ' KAPPA=-4e-06 KAPR=-4e-06 '; assert l.count(a) == 1 and l.count(' TEND=300000') == 1
            for tag, k, te in (('u2', '2e-06', 60000), ('u8', '8e-06', 30000)):
                print(f'L95_{ch}_{tag}' + l[len('L95_' + ch):].replace(a, f' KAPPA=-{k} KAPR=-{k} ').replace(' TEND=300000', f' TEND={te}'))
