# Audit 1117: 6 runs of local1107 (unchanged): jobs N of 1111 (2P1/2, tuned start) with SRET 0 (radiated power NOT returned; LL 1, SAVG 1 kept),
# U0 = |KAPPA| = KAPR = 0.8, 1.25, 2.25 x U* (U* = <P_LL> n^2 / mu = 1.77978e-7 Ha from the 1111 N runs), TEND 50 000, H 0.0025.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1111', 'runs', 'jobs1111.py')], capture_output=True, text=True, check=True).stdout.splitlines()
US = 1.77978e-7
for l in o:
    if l[0] != 'N': continue
    for tag, f in (('B080', .8), ('A125', 1.25), ('A225', 2.25)):
        u = f * US; s = l.replace('SRET=1', 'SRET=0').replace('KAPPA=-2e-07', f'KAPPA={-u:.6e}').replace('KAPR=-2e-07', f'KAPR={-u:.6e}').replace('TEND=1000000', 'TEND=50000')
        assert 'SRET=0' in s and f'KAPR={-u:.6e}' in s and 'TEND=50000' in s; print(tag + s[1:])
