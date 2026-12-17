# Audit 1108: 6 runs of local1107 (unchanged), BETA 8e-4, U0 2e-6 Ha, W 0.25, 2P1/2.  D: job S2 of 1107 (J 2.02, L 1) to TEND 1e6;  N: start at the target J 2, L 1, TEND 5e5;  M: N with half the step H 0.0025, TEND 2.5e5.
import math, os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1107', 'runs', 'jobs1107.py')], capture_output=True, text=True, check=True).stdout.splitlines()
A = {c: [l for l in o if l.startswith('S2_' + c + ' ')][0].split(' ', 1)[1] for c in ('F0', 'F1')}
for nm, J, H, T in (('D', 2.02, .005, 1000000), ('N', 2., .005, 500000), ('M', 2., .0025, 250000)):
    for c in ('F0', 'F1'): print(f"{nm}_{c} {A[c]} N0={J} E0={math.sqrt(1 - 1 / J ** 2):.10f} H={H} TEND={T}")
