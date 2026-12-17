# Audit 1111: 6 runs of local1107 (unchanged), BETA 0, U0 2e-7 Ha, W 0.25, GAM 1 / (2 tau), H 0.0025.  Base = jobs P12 / P32 of 1104.
# N: 2P1/2, tuned start (J 2.0006454, L 1.0000011: cycle means on the target);  K: 2P1/2, nominal start (J 2, L 1) as in 1104;  P: 2P3/2, start J 2, L 2.
import math, os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1104', 'runs', 'jobs1104.py')], capture_output=True, text=True, check=True).stdout.splitlines()
A = {l.split(' ', 1)[0]: l.split(' ', 1)[1] for l in o}
for nm, b, J, L, T in (('N', 'P12', 2.0006454, 1.0000011, 1000000), ('K', 'P12', 2., 1., 1000000), ('P', 'P32', 2., 2., 200000)):
    for c in ('F0', 'F1'): print(f"{nm}_{c} {A[b + '_' + c]} N0={J} E0={math.sqrt(max(0., 1 - (L / J) ** 2)):.12f} H=0.0025 BETA=0 TEND={T}")
