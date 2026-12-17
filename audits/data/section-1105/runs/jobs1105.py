# Audit 1105: 8 runs of ../section-1104/local1104.cpp FORM 1, start A of 1104 (2P1/2, J 2.02, L 1, W 0.25).  G1, G3, G10: U0 1e-5, GAM 1e-5, 3e-5, 1e-4, TEND 200 000;  S: U0 and GAM of G3 divided by 3, TEND 600 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1104', 'runs', 'jobs1104.py')], capture_output=True, text=True, check=True).stdout.splitlines()
A = {c: [l for l in o if l.startswith('A_' + c + ' ')][0].split(' ', 1)[1] for c in ('F0', 'F1')}
for nm, g, U, T in (('S', 1e-5, 1e-5 / 3, 600000), ('G1', 1e-5, 1e-5, 200000), ('G3', 3e-5, 1e-5, 200000), ('G10', 1e-4, 1e-5, 200000)):
    for c in ('F0', 'F1'): print(f"{nm}_{c} {A[c]} GAM={g} KAPPA=-{U} KAPR=-{U} TEND={T}")
