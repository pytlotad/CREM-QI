# Audit 1122: 2 blind runs of local1107 (unchanged): job W0250 of 1120 (2P1/2, Z1 + Z2, SRET 0, psi 2.25 U*) at W 0.125 with U0_chi = 2 N_def / Cap_syn(0.125),
# Cap_syn from out/synth1122.txt (env CAPS, required: set from the synthetic result BEFORE the runs, by the rule in prereg1122.txt); TEND 50 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1120', 'runs', 'jobs1120.py')], capture_output=True, text=True, check=True).stdout.splitlines()
u = 2 * 1.459e-7 / float(os.environ['CAPS'])
for l in o:
    if l.startswith('W0250'): s = l.replace('KAPR=-8.658754e-06', f'KAPR={-u:.6e}').replace(' W=0.25 ', ' W=0.125 '); assert f'KAPR={-u:.6e}' in s and ' W=0.125 ' in s; print('B' + s[1:])
