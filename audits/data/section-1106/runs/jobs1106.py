# Audit 1106: 8 runs of local1106 FORM 1, MAS 3 (smooth Maslov phase of chi), 2P1/2, W 0.25, U0 1e-5, TEND 200 000.  A (J 2.02, L 1), B (2, 1.02), C (2, 0.98) as in 1104 at GAM 1 / (2 tau) = 7.559e-9;  G: start A at GAM 1e-4 (1105).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1104', 'runs', 'jobs1104.py')], capture_output=True, text=True, check=True).stdout.splitlines()
J = {l.split(' ', 1)[0]: l.split(' ', 1)[1].replace('MAS=1', 'MAS=3') for l in o}
for nm in 'ABC':
    for c in ('F0', 'F1'): print(f"{nm}_{c} {J[f'{nm}_{c}']}")
for c in ('F0', 'F1'): print(f"G_{c} {J[f'A_{c}']} GAM=1e-4")
