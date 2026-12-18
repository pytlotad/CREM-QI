# Audit 1114: 4 runs of local1107 (unchanged), H 0.0025, BETA 0, U0 2e-7 Ha, W 0.25, to TEND 1 000 000.
# P: 2P3/2 as job P of 1111 (start J 2, L 2), only TEND 1e6 instead of 2e5 (the first 2e5 must repeat 1111 line by line).
# Q: 2P3/2 from another start: J 2.0006454 (the J offset of N vs K in 1111), L 2 -> E0 = sqrt(1 - (L / J)^2).
import math, os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1111', 'runs', 'jobs1111.py')], capture_output=True, text=True, check=True).stdout.splitlines()
for l in o:
    if l[0] == 'P':
        p = l.replace('TEND=200000', 'TEND=1000000'); print(p)
        J = 2.0006454; print('Q' + p[1:].replace(' H=0.0025', f" N0={J} E0={math.sqrt(1 - (2 / J) ** 2):.12f} H=0.0025"))
