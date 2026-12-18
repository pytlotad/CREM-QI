# Audit 1119: 6 runs of local1107 (unchanged): jobs A225 of 1117 (2P1/2, SRET 0, psi U0 = 2.25 U* = 4.0045e-7 Ha) with the chi coupling U0_chi = -KAPR
# = 0.5 / 1 / 2 x U*_chi, U*_chi = N_def / Cap = 1.459e-7 / 0.0319 = 4.57e-6 Ha (Cap from 1117 A225, see prereg); TEND 50 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1117', 'runs', 'jobs1117.py')], capture_output=True, text=True, check=True).stdout.splitlines()
UC = 4.57e-6
for l in o:
    if not l.startswith('A225'): continue
    for tag, f in (('C050', .5), ('C100', 1.), ('C200', 2.)):
        old = 'KAPR=-4.004505e-07'; assert old in l; s = l.replace(old, f'KAPR={-f * UC:.6e}'); print(tag + s[4:])
