# Audit 1107: 8 runs of local1107 FORM 1 with the overwritten trace, BETA 8e-4, GAM 1 / (2 tau) = 7.559e-9, 2P1/2, W 0.25, start L 1.  S2: U0 2e-6, J 2.02;  S3: U0 3.33e-6, J 2.02;  T3: U0 3.33e-6, J 2.03;  Q: U0 1e-5, J 2.02.
import math, os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1104', 'runs', 'jobs1104.py')], capture_output=True, text=True, check=True).stdout.splitlines()
A = {c: [l for l in o if l.startswith('A_' + c + ' ')][0].split(' ', 1)[1] for c in ('F0', 'F1')}
for nm, J, U, T in (('S2', 2.02, 2e-6, 500000), ('S3', 2.02, 1e-5 / 3, 300000), ('T3', 2.03, 1e-5 / 3, 300000), ('Q', 2.02, 1e-5, 150000)):
    for c in ('F0', 'F1'): print(f"{nm}_{c} {A[c]} BETA=8e-4 N0={J} E0={math.sqrt(1 - 1 / J ** 2):.10f} KAPPA=-{U} KAPR=-{U} TEND={T}")
