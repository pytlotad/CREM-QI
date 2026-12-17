# Audit 1109: 6 runs of local1107 (unchanged), U0 2e-6 Ha, W 0.25, GAM 1 / (2 tau), 2P1/2, start L 1, TEND 5e5.  Z: BETA 0, J 2.02;  Y: BETA 0, J 2.03;  B: BETA 2e-4, J 2.02.  (S2 of 1107 = the same with BETA 8e-4, J 2.02.)
import math, os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1107', 'runs', 'jobs1107.py')], capture_output=True, text=True, check=True).stdout.splitlines()
A = {c: [l for l in o if l.startswith('S2_' + c + ' ')][0].split(' ', 1)[1] for c in ('F0', 'F1')}
for nm, J, b in (('Z', 2.02, 0), ('Y', 2.03, 0), ('B', 2.02, 2e-4)):
    for c in ('F0', 'F1'): print(f"{nm}_{c} {A[c]} N0={J} E0={math.sqrt(1 - 1 / J ** 2):.10f} BETA={b}")
