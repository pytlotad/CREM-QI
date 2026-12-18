# Audit 1112: 6 short runs of local1112 (local1107 + OFFX, OFFY), job N of 1111 (2P1/2, BETA 0, U0 2e-7, H 0.0025, tuned start) with TEND 20 000; the atom starts shifted.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1111', 'runs', 'jobs1111.py')], capture_output=True, text=True, check=True).stdout.splitlines()
A = {c: [l for l in o if l.startswith('N_' + c + ' ')][0].split(' ', 1)[1].replace('TEND=1000000', 'TEND=20000') for c in ('F0', 'F1')}
for nm, c, x, y in (('O', 'F0', 0, 0), ('X', 'F0', 2, 0), ('M', 'F0', -2, 0), ('Y', 'F0', 0, 2), ('O', 'F1', 0, 0), ('Y', 'F1', 0, 2)): print(f"{nm}_{c} {A[c]} OFFX={x} OFFY={y}")
